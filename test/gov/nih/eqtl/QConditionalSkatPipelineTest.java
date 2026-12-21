/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.*;
import gov.nih.gpu.*;
import gov.nih.gpu.cpu.CpuBackend;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/** Overlapping physical windows, aliased singletons and a separate trans locus. */
class QConditionalSkatPipelineTest {
    static final String FIXED = "WHI,CARDIA,x,FHS_batch,WHI_x2,CARDIA_year2";
    static final String[] IDS = {"1:100:A:C","1:2600:A:C","1:2700:G:T","1:5100:A:G","2:400:C:T"};
    static void fixture(Path directory) throws Exception {
        var data = QPooledPedigreeModelTest.data();
        String header = "ID," + String.join(",", data.ids()) + "\n";
        int n = data.ids().length;
        int[][] g = new int[IDS.length][n];
        for (int i : new int[]{1,9,49,56,71,81}) g[0][i] = 1;
        g[1][3] = 1;
        g[2][3] = 1;
        for (int i : new int[]{5,19,45,52,61,85}) g[3][i] = 1;
        for (int i : new int[]{7,15,47,55,66,90}) g[4][i] = 1;
        var genotype = new StringBuilder(header);
        for (int k=0; k<IDS.length; k++) {
            genotype.append(IDS[k]);
            for (int d : g[k]) genotype.append(',').append(d);
            genotype.append('\n');
        }
        Files.writeString(directory.resolve("genotype.csv"),genotype);
        var cov = Files.readAllLines(QPooledPedigreeModelTest.ROOT.resolve("data.csv"));
        var covariates = new StringBuilder(cov.get(0)).append(",lead1,lead2,flank\n");
        for (int i=0; i<n; i++) covariates.append(cov.get(i+1)).append(',').append(g[0][i])
            .append(',').append(g[1][i]).append(',').append(g[3][i]).append('\n');
        Files.writeString(directory.resolve("covariates.csv"),covariates);
        var expression = new StringBuilder(header).append("trait.1");
        for (int i=0; i<n; i++) expression.append(',').append(i==95?"NA":
            Double.toString(data.y()[i]+12*g[0][i]+6*g[3][i]+4*g[4][i]));
        Files.writeString(directory.resolve("expression.csv"),expression.append('\n'));
        Files.writeString(directory.resolve("positions.tsv"),"ID\tCHROM\tPOS\ntrait.1\tchr1\t4000\n");
    }
    static List<String> options(Path dir,String out) {
        return new ArrayList<>(List.of("--genotype",dir.resolve("genotype.csv").toString(),
            "--expression",dir.resolve("expression.csv").toString(),"--covariates",dir.resolve("covariates.csv").toString(),
            "--output",dir.resolve(out).toString(),"--genotype-id-column","ID","--expression-id-column","ID",
            "--fixed-covariates",FIXED,"--pedigree",QPooledPedigreeModelTest.ROOT.resolve("pedigree.tsv").toString(),
            "--mixed-null-fitter","pedigree-block","--residual-group-column","Group","--pedigree-group","FHS",
            "--reml-max-iterations","1000","--analysis","skat","--window-size","5000","--window-stride","2500",
            "--pooled-skat-maf-cutoffs","0.1","--set-degenerate","skip","--keep-checkpoints",
            "--cache-dir",dir.resolve("cache").toString()));
    }
    static void execute(List<String> args) throws Exception {
        var c=QeQTLCommandLine.parse(args.toArray(String[]::new)).config();
        QeQTLAnalysis.config=c;
        QeQTLAnalysis.profiler=new QeQTLProfiler(false);
        QeQTLAnalysis.gpuPrecision=GpuPrecision.FP64;
        try(var ctx=new CpuBackend().discoverGpuDevices().get(0).openContext()) {
            QeQTLAnalysis.mContexts=new GpuContext[]{ctx};
            QeQTLAnalysis.runMatrixAnalysis(new QeQTLAnalysis(),c.getGenotypeFilename(),c.getExpressionFilename(),
                c.getCovariateFilename(),c.getFixedCovariates(),null,"none",Double.NaN,0,true,16,1,c.getGenotypeFileFormat().equals("auto")?"csv":c.getGenotypeFileFormat());
        } finally { QeQTLAnalysis.config=null; QeQTLAnalysis.mContexts=null; }
    }
    static void condition(List<String> args,Path dir,boolean trans) {
        args.addAll(List.of(trans?"--conditional-trans":"--conditional-cis","--trait-positions",
            dir.resolve("positions.tsv").toString(),"--mixed-cis-window","10000","--conditional-p","1"));
    }

    @Test void marginalOverlapAndIndependentDosageReference(@TempDir Path dir) throws Exception {
        fixture(dir);
        var marginal=options(dir,"marginal.csv");
        execute(marginal);
        var augmented=options(dir,"augmented.csv");
        augmented.set(augmented.indexOf("--fixed-covariates")+1,FIXED+",lead1,lead2");
        execute(augmented);
        var cis=options(dir,"cis.csv");
        condition(cis,dir,false);
        execute(cis);
        var calls=Files.readAllLines(dir.resolve("cis.csv"));
        assertEquals(3,calls.size(),calls.toString());
        var marginalRows=Files.readAllLines(dir.resolve("marginal.csv"));
        var augmentedRows=Files.readAllLines(dir.resolve("augmented.csv"));
        // The grid window starting at 5001 contains the new flank alone.
        checkScore(calls.get(0),calls.get(1),marginalRows,"1:1-5000");
        checkScore(calls.get(0),calls.get(2),augmentedRows,"1:5001-10000");
        var audit=Files.readAllBytes(dir.resolve("cis.csv.sets.tsv"));
        cis.add("--resume");
        execute(cis);
        assertEquals(calls,Files.readAllLines(dir.resolve("cis.csv")));
        assertArrayEquals(audit,Files.readAllBytes(dir.resolve("cis.csv.sets.tsv")));
        cis.addAll(List.of("--skat-conditioning","burden"));
        assertThrows(java.io.IOException.class,()->execute(cis));
    }
    @Test void transRetainsCisAdjustmentForAllConditioningModes(@TempDir Path dir) throws Exception {
        fixture(dir);
        var all=options(dir,"full-cis-reference.csv");
        all.set(all.indexOf("--fixed-covariates")+1,FIXED+",lead1,lead2,flank");
        execute(all);
        for (String mode:List.of("svd","burden","kernel")) {
            String output="trans-"+mode+".csv";
            var args=options(dir,output);
            condition(args,dir,true);
            args.addAll(List.of("--skat-conditioning",mode));
            execute(args);
            var selected=Files.readAllLines(dir.resolve(output));
            assertEquals(2,selected.size(),selected.toString());
            assertTrue(selected.get(1).startsWith("\"2:1-5000\",\"trait.1\",trans,1,"),selected.toString());
            assertTrue(selected.get(1).contains("1:1-5000;1:"),selected.toString());
            if (mode.equals("svd")) checkScore(selected.get(0),selected.get(1),
                Files.readAllLines(dir.resolve("full-cis-reference.csv")),"2:1-5000");
            var audit=Files.readString(dir.resolve(output+".sets.tsv"));
            assertTrue(audit.contains("\tno-new-variants\t") || audit.contains("\tzero-conditional-rank\t"));
            if (mode.equals("kernel")) assertTrue(audit.contains("kernel:1:1-5000="));
        }
    }

    @Test void protectsConditionalCheckpointFromReportDestinations(@TempDir Path dir) throws Exception {
        fixture(dir);
        Path state=dir.resolve("checkpoint");
        for (Path conflict:List.of(state.resolve("manifest.properties"),state.resolve("audit/trait-digests.bin"),
                Path.of(state+".owner.lock"),Path.of(state+".uncommitted/audit/retained-part"))) {
            var args=options(dir,"out.csv");
            condition(args,dir,false);
            args.addAll(List.of("--checkpoint-dir",state.toString(),"--set-audit-output",conflict.toString()));
            var failure=assertThrows(IllegalArgumentException.class,()->execute(args));
            assertTrue(failure.getMessage().contains("overlaps conditional SKAT checkpoint"),failure::getMessage);
            assertFalse(Files.exists(state));
            assertFalse(Files.exists(conflict));
            assertFalse(Files.exists(dir.resolve("out.csv.missingness.tsv")));
        }
    }

    @Test void resumesEitherHalfOfConditionalSkatPair(@TempDir Path dir) throws Exception {
        fixture(dir);
        var args=options(dir,"replay.csv");
        condition(args,dir,true);
        execute(args);
        Path out=dir.resolve("replay.csv"),audit=Path.of(out+".sets.tsv");
        byte[] rows=Files.readAllBytes(out),log=Files.readAllBytes(audit);
        assertTrue(Files.readAllLines(out).size()>1);
        Path cp=Path.of(out+".conditional-skat-checkpoint"),prior=dir.resolve("original-pair");
        String signature=QAnalysisCheckpoint.storedSignature(cp);
        Files.move(cp,prior);
        try (var empty=QPooledResultCheckpoint.open(cp,signature,1,false)) {
            assertFalse(empty.isComplete(0));
        }
        Files.move(prior.resolve("audit"),cp.resolve("audit"));
        args.add("--resume");
        execute(args);
        assertArrayEquals(rows,Files.readAllBytes(out));
        assertArrayEquals(log,Files.readAllBytes(audit));

        Files.move(cp.resolve("audit"),dir.resolve("completed-audit"));
        execute(args);
        assertArrayEquals(rows,Files.readAllBytes(out));
        assertArrayEquals(log,Files.readAllBytes(audit));
    }

    @Test void signedPartnerRejectsChangedReplay(@TempDir Path dir) throws Exception {
        try (var cp=QPooledResultCheckpoint.open(dir.resolve("result"),"fixture",1,false)) {
            cp.writeBlock(0,w->w.write("selected\n"));
            cp.writeOrVerifyBlock(0,w->w.write("selected\n"));
            assertThrows(java.io.IOException.class,()->cp.writeOrVerifyBlock(0,w->w.write("different\n")));
            assertTrue(cp.matchesCommittedText(0,"selected\n"));
        }
    }

    @Test void csvVcfAndBcfAgreeAfterObservedMaskAndAlignment(@TempDir Path dir) throws Exception {
        fixture(dir);
        var rows=Files.readAllLines(dir.resolve("genotype.csv"));
        String[] samples=rows.get(0).split(",");
        var vcf=new StringBuilder("##fileformat=VCFv4.2\n##contig=<ID=1,length=100000>\n##contig=<ID=2,length=100000>\n")
            .append("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
            .append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
        for (int i=samples.length-1;i>0;i--) vcf.append('\t').append(samples[i]);
        vcf.append('\n');
        for (String row:rows.subList(1,rows.size())) {
            String[] data=row.split(","), variant=data[0].split(":");
            vcf.append(String.join("\t",variant[0],variant[1],".",variant[2],variant[3],".","PASS",".","GT"));
            for (int i=data.length-1;i>0;i--) vcf.append(data[i].equals("1")?"\t0/1":"\t0/0");
            vcf.append('\n');
        }
        Path text=dir.resolve("genotype.vcf");
        Files.writeString(text,vcf);
        Path binary=QSlidingWindowAnalysisTest.makeBcf22Fixture(dir,text);
        for (String format:List.of("csv","vcf","bcf")) {
            var args=options(dir,format+".out");
            condition(args,dir,true);
            if (!format.equals("csv")) {
                args.set(args.indexOf("--genotype")+1,(format.equals("bcf")?binary:text).toString());
                args.addAll(List.of("--genotype-format",format,"--genotype-field","GT","--min-mac","0",
                    "--min-maf","0","--sample-alignment","strict"));
            }
            execute(args);
            for(String suffix:List.of(".out",".out.sets.tsv"))
                assertArrayEquals(Files.readAllBytes(dir.resolve("csv"+suffix)),Files.readAllBytes(dir.resolve(format+suffix)),format+suffix);
        }
    }

    @Test void constantPrespecifiedBurdenPreservesTargetScoreAndDegreesOfFreedom(@TempDir Path dir) throws Exception {
        fixture(dir);
        checkConstantBurden(dir);
    }

    @Test void fractionalPrespecifiedBurdenAlsoPreservesTargetScoreAndDegreesOfFreedom(@TempDir Path dir) throws Exception {
        fixture(dir);
        Path genotype=dir.resolve("genotype.csv");
        var rows=Files.readAllLines(genotype);
        for (int i : new int[]{2,3}) {
            String[] calls=rows.get(i).split(",");
            assertEquals("1",calls[4]);
            calls[4]="0.001";
            rows.set(i,String.join(",",calls));
        }
        Files.write(genotype,rows);
        checkConstantBurden(dir);
    }

    private static void checkConstantBurden(Path dir) throws Exception {
        Path members=dir.resolve("sets.tsv"),seeds=dir.resolve("seeds.tsv");
        Files.writeString(members,"SET_ID\tVARIANT_ID\tREF\tALT\tEFFECT_ALLELE\n"
            +"target\t1:100:A:C\tA\tC\tC\n"
            +"pair\t1:2600:A:C\tA\tC\tC\npair\t1:2700:G:T\tG\tT\tG\n");
        Files.writeString(seeds,"Trait_ID\tSet_ID\ntrait.1\tpair\n");
        var args=options(dir,"base.csv");
        for(String key:List.of("--window-size","--window-stride")) {
            int i=args.indexOf(key);
            args.subList(i,i+2).clear();
        }
        args.addAll(List.of("--variant-sets",members.toString()));
        execute(args);
        args.set(args.indexOf("--output")+1,dir.resolve("adjusted.csv").toString());
        condition(args,dir,false);
        args.addAll(List.of("--skat-conditioning","burden","--skat-conditioning-windows",seeds.toString()));
        execute(args);
        var selected=Files.readAllLines(dir.resolve("adjusted.csv"));
        assertEquals(2,selected.size());
        assertTrue(selected.get(1).startsWith("\"target\",\"trait.1\",cis,1,"));
        checkScore(selected.get(0),selected.get(1),Files.readAllLines(dir.resolve("base.csv")),"target");
        var header=List.of(selected.get(0).split(","));
        var row=selected.get(1).split(",");
        assertEquals("95",row[header.indexOf("N")]);
        assertEquals("0",row[header.indexOf("Added_fixed_rank")]);
        assertEquals("88",row[header.indexOf("Null_residual_DF")]);
    }

    @Test void prescribedFlankIsAdjustedBeforeStrongerLeadAndBindsResume(@TempDir Path dir) throws Exception {
        fixture(dir);
        var reference=options(dir,"reference.csv");
        reference.set(reference.indexOf("--fixed-covariates")+1,FIXED+",flank");
        execute(reference);
        var args=options(dir,"seeded.csv");
        condition(args,dir,false);
        Path seeds=dir.resolve("seed.tsv");
        Files.writeString(seeds,"Trait_ID\tSet_ID\ntrait.1\t1:5001-10000\n");
        args.addAll(List.of("--skat-conditioning-windows",seeds.toString()));
        execute(args);
        var rows=Files.readAllLines(dir.resolve("seeded.csv"));
        assertEquals(2,rows.size());
        assertTrue(rows.get(1).contains("\"1:5001-10000\""));
        checkScore(rows.get(0),rows.get(1),Files.readAllLines(dir.resolve("reference.csv")),"1:1-5000");
        assertTrue(Files.readString(dir.resolve("seeded.csv.sets.tsv")).contains("\tprespecified\t"));
        args.add("--resume");
        execute(args);
        Files.writeString(seeds,"Trait_ID\tSet_ID\ntrait.1\t1:1-5000\n");
        assertThrows(java.io.IOException.class,()->execute(args));
    }

    static void checkScore(String header,String actual,List<String> reference,String id) {
        String expected=reference.stream().filter(s->s.startsWith("\""+id+"\",")).findFirst().orElseThrow();
        List<String> expectedFields=List.of(reference.get(0).split(","));
        List<String> actualFields=List.of(header.split(","));
        for (String field:List.of("Statistic","P_value")) {
            double e=Double.parseDouble(expected.split(",")[expectedFields.indexOf(field)]);
            double a=Double.parseDouble(actual.split(",")[actualFields.indexOf(field)]);
            assertEquals(e,a,Math.max(1e-25,Math.abs(e)*1e-5),id+" "+field);
        }
    }
}
