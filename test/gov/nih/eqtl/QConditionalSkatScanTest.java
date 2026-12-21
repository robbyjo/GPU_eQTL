/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import gov.nih.eqtl.QPooledScoreRunner.CisIndex;
import gov.nih.eqtl.io.*;
import gov.nih.eqtl.settest.*;
import gov.nih.gpu.SpectralLinearAlgebra;
import java.io.StringWriter;
import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class QConditionalSkatScanTest {
    @Test void boundsAlignedReadsAndIncludesSelectedDosagesInTheNextWindowBudget() {
        long budget = 1L << 20;
        assertEquals(2, QConditionalSkatData.rawBatchRows(50_000, budget));
        assertEquals(1, QConditionalSkatData.rawBatchRows(500_000, budget));
        assertTrue(QConditionalSkatSelection.workspaceBytes(10, 100, 0, false) < budget);
        assertTrue(QConditionalSkatSelection.workspaceBytes(10, 100, 2_000, false) > budget);
        assertTrue(QConditionalSkatSelection.workspaceBytes(150, 10, 0, true) > budget);
    }

    @Test void classifyPhysicalWindowsEvenWhenTheFlankHasNoVariants(@TempDir Path dir) throws Exception {
        Path path = dir.resolve("dosages.csv");
        Files.writeString(path, "ID,A,B,C\nchr1:2600:A:G,0,0,1\n2:501:A:C,0,1,0\n");
        int[] order = {0, 1, 2};
        var dosages = new QDelimitedMatrixSource(path, new char[]{','}, "#");
        var sets = QVariantSetTable.fromSlidingWindows(dosages, order, 5000, 2500, 2);
        var windows = new QConditionalSkatWindows(sets, true);
        var panel = windows.panel(new CisIndex.Interval("1", 1, 5000), true);
        assertEquals(List.of("chr1:1-5000"), panel.cis().stream().map(w -> w.set().id()).toList());
        assertEquals(List.of("chr1:2501-7500"), panel.boundary().stream().map(w -> w.set().id()).toList());
        assertEquals(List.of("2:1-5000"), panel.trans().stream().map(w -> w.set().id()).toList());
        assertTrue(windows.panel(new CisIndex.Interval("1", 1, 5000), false).trans().isEmpty());
    }

    @Test void kernelWithDifferentIdsAndIdenticalCarrierPatternsIsIndistinguishable(@TempDir Path dir) throws Exception {
        QConditionalSkatPipelineTest.fixture(dir);
        Path genotype = dir.resolve("genotype.csv");
        String original = Files.readAllLines(genotype).get(1);
        String alias = "1:9000:G:T";
        Files.writeString(genotype, alias + original.substring(original.indexOf(',')) + "\n", StandardOpenOption.APPEND);
        Path sets = dir.resolve("definitions.tsv");
        Files.writeString(sets, "SET_ID\tVARIANT_ID\tREF\tALT\tEFFECT_ALLELE\n"
            + "lead\t1:100:A:C\tA\tC\tC\nflank\t" + alias + "\tG\tT\tT\n");
        var args = QConditionalSkatPipelineTest.options(dir,"out.csv");
        QConditionalSkatPipelineTest.condition(args,dir,false);
        for (String option : List.of("--window-size","--window-stride")) {
            int index = args.indexOf(option);
            args.subList(index,index+2).clear();
        }
        args.addAll(List.of("--variant-sets",sets.toString(),"--skat-conditioning","kernel"));
        QConditionalSkatPipelineTest.execute(args);
        List<String> output=Files.readAllLines(dir.resolve("out.csv"));
        assertEquals(2,output.size());
        assertTrue(output.get(1).startsWith("\"lead\","));
        var audit=Files.readAllLines(dir.resolve("out.csv.sets.tsv"));
        var header=Arrays.asList(audit.get(0).split("\t"));
        var row=Arrays.asList(audit.stream().filter(line -> line.contains("\tindistinguishable-kernel\t"))
            .findFirst().orElseThrow().split("\t",-1));
        assertEquals("flank",row.get(header.indexOf("Set_ID")));
        assertEquals(alias,row.get(header.indexOf("Added_variant_IDs")));
        assertEquals("NA",row.get(header.indexOf("P_value")));
        assertEquals("NA",row.get(header.indexOf("Conditional_rank")));
    }

    @Test void losslessSparseDosagesAndBoundedCache(@TempDir Path dir) throws Exception {
        int n=512;
        int[] order=IntStream.range(0,n).toArray();
        StringBuilder matrix=new StringBuilder("ID");
        for (int i:order) matrix.append(",S").append(i);
        matrix.append('\n');
        Path setPath = dir.resolve("set.tsv");
        StringBuilder set=new StringBuilder("SET_ID\tVARIANT_ID\tREF\tALT\tEFFECT_ALLELE\tWEIGHT\n");
        double[][] original=new double[6][n];
        for (int j=0;j<original.length;j++) {
            String id="1:"+(100+j)+":A:G";
            original[j][n-1-j]=.35+j*.08;
            original[j][200+j]=Double.NaN;
            matrix.append(id);
            for(double d:original[j]) matrix.append(',').append(Double.isNaN(d)?"NA":Double.toString(d));
            matrix.append('\n');
            set.append("A\t").append(id).append("\tA\tG\t").append(j%2==0?"G":"A").append("\t1\n");
        }
        Files.writeString(setPath,set);
        Path input=dir.resolve("genotypes.csv");
        Files.writeString(input,matrix);
        var source=new QDelimitedMatrixSource(input,new char[]{','},"#");
        var windows=new QConditionalSkatWindows(QVariantSetTable.load(setPath),false);
        var list=windows.panel(new CisIndex.Interval("1",1,1000),false).cis();
        int[] mask=IntStream.range(0,n).filter(k -> k!=11 && k!=321).toArray();
        try(var raw=QRawMatrixCache.openOrBuild(dir.resolve("raw"),"cache",source,order,16,false)) {
            Map<String,Integer> index=new HashMap<>();
            var ids=raw.indexedRowIds();
            for(int j=0;j<ids.length;j++) index.put(ids[j],j);
            // This budget cannot fit even one dense row. All six sparse rows must remain resident.
            var data=new QConditionalSkatData(raw,order,index,mask,QSetTestPolicy.unfiltered(QMissingValuePolicy.MEAN),.01,3200,"svd");
            var flank=data.prepare(list,Set.of()).get(0);
            assertEquals(6,flank.carriers());
            double[][] reconstructed=flank.condition().dosages();
            for (int j=0;j<original.length;j++) {
                double[] expected=QPooledSkatTile.centered(original[j],mask,j%2==0,QMissingValuePolicy.MEAN);
                assertArrayEquals(bits(expected),bits(reconstructed[j]));
                assertTrue(flank.added().get(j).row().dosage().bytes()<160);
            }
            data.prepare(list,Set.of(ids[0]));
            assertEquals(6,raw.indexedReadStatistics().selectedRows());
            var disabled=new QConditionalSkatData(raw,order,index,mask,QSetTestPolicy.unfiltered(QMissingValuePolicy.MEAN),.01,0,"svd");
            disabled.prepare(list,Set.of());
            disabled.prepare(list,Set.of());
            assertEquals(18,raw.indexedReadStatistics().selectedRows());
        }
        double[] signed=new double[32];
        signed[11]=-0.0;
        signed[29]=Double.MIN_VALUE;
        assertArrayEquals(bits(signed),bits(new QConditionalSkatData.Dosage(signed).values()));
        double[] dense=IntStream.range(0,n).mapToDouble(i -> .001*i).toArray();
        assertSame(dense,new QConditionalSkatData.Dosage(dense).values());
    }

    private static long[] bits(double[] row) {
        return Arrays.stream(row).mapToLong(Double::doubleToRawLongBits).toArray();
    }

    @Test void twoRoundsAndStoppingScanUseSameScoresWithFewerPhysicalRows(@TempDir Path dir) throws Exception {
        var fixture = QPooledPedigreeModelTest.data();
        int n = fixture.ids().length, count = 32;
        int[] order = IntStream.range(0,n).toArray();
        StringBuilder csv = new StringBuilder("ID,").append(String.join(",", fixture.ids())).append('\n');
        for (int j = 0; j < count; j++) {
            csv.append("1:").append(1 + j*500).append(":A:C");
            for (int i = 0; i < n; i++) csv.append(',').append(i == (j/2*13 + 3)%n ? 1 : 0);
            csv.append('\n');
        }
        Path file = dir.resolve("g.csv");
        Files.writeString(file, csv);
        var dosages = new QDelimitedMatrixSource(file, new char[]{','}, "#");
        int[] mask = IntStream.range(0,n).filter(i -> i != n-1).toArray();
        var y = Arrays.stream(mask).mapToDouble(i -> fixture.y()[i]).toArray();
        var baseline = QPooledPedigreeModelTest.model(fixture).geometry(mask).fit(y);
        var definitions = QVariantSetTable.fromSlidingWindows(dosages, order, 4000, 2000, 32);
        var region = new CisIndex.Interval("1", 1, 30000);
        var config = new QeQTLAnalysisConfig(new HashMap<>());
        config.set("window_size","4000"); config.set("conditional_p","1");
        config.set("conditional_max_signals","2"); config.set("set_degenerate","skip");
        double[] times = new double[2];
        long[] reads = new long[2], calls = new long[2];
        String[][] audit = new String[2][];
        for (int schedule = 0; schedule < 2; schedule++) {
            config.set("pooled_skat_schedule", schedule == 0 ? "direct" : "shared");
            config.set("conditional_cache_mb", schedule == 0 ? "0" : "8");
            var selector = new QConditionalSkatSelection(config, definitions);
            var diagnostics = new StringWriter();
            try (var raw = QRawMatrixCache.openOrBuild(dir.resolve("cache"), "fixture", dosages, order, 16, false);
                 var ops = new QSetMatrixOperations(null); var algebra = SpectralLinearAlgebra.open()) {
                long start = System.nanoTime();
                selector.run("trait","mask",region,.01,baseline,y,raw,order,ops,algebra,new StringWriter(),diagnostics);
                times[schedule] = (System.nanoTime() - start)/1e9;
                reads[schedule] = raw.indexedReadStatistics().selectedRows();
                calls[schedule] = raw.indexedReadStatistics().selectionCalls();
            }
            audit[schedule] = diagnostics.toString().split("\n");
        }
        assertEquals(audit[0].length, audit[1].length);
        var columns = Arrays.asList(QConditionalSkatSelection.AUDIT.split("\t"));
        int status = columns.indexOf("Status"), p = columns.indexOf("P_value");
        int statistic = columns.indexOf("Statistic");
        for (int i = 0; i < audit[0].length; i++) {
            String[] a = audit[0][i].split("\t",-1), b = audit[1][i].split("\t",-1);
            assertEquals(a[4], b[4]);
            assertEquals(a[status], b[status]);
            assertEquals(a[columns.indexOf("Added_variant_IDs")], b[columns.indexOf("Added_variant_IDs")]);
            if (!a[p].equals("NA")) {
                assertEquals(Double.parseDouble(a[p]), Double.parseDouble(b[p]), 1e-8);
                double expected = Double.parseDouble(a[statistic]);
                assertEquals(expected, Double.parseDouble(b[statistic]), 1e-9*Math.max(1,Math.abs(expected)));
            }
        }
        assertEquals(count, reads[1]);
        assertTrue(reads[0] > 2*reads[1]);
        assertTrue(calls[0] > calls[1]);
        System.out.printf(Locale.ROOT, "Conditional SKAT synthetic scan, %d samples, %d variants, %d windows; direct reads=%d batches=%d seconds=%.6f; shared reads=%d batches=%d seconds=%.6f%n",
            mask.length, count, definitions.sets().size(), reads[0], calls[0], times[0], reads[1], calls[1], times[1]);
    }
}
