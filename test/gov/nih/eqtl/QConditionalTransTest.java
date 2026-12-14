/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static gov.nih.eqtl.QPooledConditionalPipelineTest.run;
import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class QConditionalTransTest {
    private static final String[] SNP={"1:50:A:G","1:250:A:C","1:149:G:A","1:251:T:C","2:100:G:C","1:49:C:G"};
    // The two cis boundary SNPs are aliases. The third cis SNP is a noisy proxy.
    // The last trans SNP is a perfect cis tag and must disappear after conditioning.
    private QeQTLAnalysisConfig fixture(Path root)throws Exception {
        var config=QPooledConditionalPipelineTest.config(root);
        var d=QPooledPedigreeModelTest.data();
        Random random=new Random(7295);
        double[][] g=new double[SNP.length][96];
        double[] response=new double[96];
        for (int i=0;i<96;i++) {
            g[0][i]=random.nextInt(3);
            g[1][i]=g[0][i];
            g[2][i]=i%6==0?random.nextInt(3):g[0][i];
            g[3][i]=random.nextInt(3);
            g[4][i]=random.nextInt(3);
            g[5][i]=g[0][i];
            response[i]=8*g[0][i]+3*g[3][i]+1.6*g[4][i]+.30*d.y()[i];
        }
        String header="ID,"+String.join(",",d.ids())+"\n";
        StringBuilder genotypes=new StringBuilder(header),traits=new StringBuilder(header);
        for (int row=0;row<g.length;row++) {
            genotypes.append(SNP[row]);
            for (double value:g[row]) genotypes.append(',').append(value);
            genotypes.append('\n');
        }
        for (String trait:List.of("full.1","missing.1","trans-only.1")) {
            traits.append(trait);
            for (int i=0;i<96;i++) {
                traits.append(',');
                if (!trait.equals("missing.1") || (i!=7 && i!=52))
                    traits.append(trait.equals("trans-only.1")?3*g[3][i]+.30*d.y()[i]:response[i]);
            }
            traits.append('\n');
        }
        Files.writeString(root.resolve("g.csv"),genotypes);
        Files.writeString(root.resolve("y.csv"),traits);
        Files.writeString(root.resolve("pos.tsv"),"ID\tCHROM\tPOS\nfull.1\t1\t150\nmissing.1\tchr1\t150\ntrans-only.1\t1\t150\n");
        config.set("conditional_cis","false");
        config.set("conditional_trans","true");
        return config;
    }
    private static String[] fields(String row) { return row.replace("\"","").split(",",-1); }
    @Test void fixedNullCovariancePrecedesCisAndImportedResultsMatch(@TempDir Path root)throws Exception {
        var config=fixture(root);config.set("conditional_covariance","fixed-null");config.set("conditional_p","0.05");
        config.set("mixed_null_cache_dir",root.resolve("shared-fixed-nulls").toString());
        config.set("conditional_trans","false");config.set("conditional_cis","true");output(config,root,"fixed-cis.csv");run(config);
        config.set("conditional_trans","true");config.set("conditional_cis","false");output(config,root,"fixed-demand.csv");run(config);
        config.set("conditional_cis_results",root.resolve("fixed-cis.csv").toString());output(config,root,"fixed-imported.csv");run(config);
        assertArrayEquals(Files.readAllBytes(root.resolve("fixed-demand.csv")),Files.readAllBytes(root.resolve("fixed-imported.csv")));
        var rows=results(root,"fixed-imported.csv");assertFalse(rows.isEmpty());
        for(String[] row:rows){assertEquals("conditional-trans-fixed-null-pedigree-block-score",row[8]);assertEquals("fixed-null",row[22]);assertEquals("7",row[23]);assertEquals("true",row[27]);assertEquals("1",row[28]);assertEquals("0",row[29]);}
        config.set("conditional_covariance","refit");output(config,root,"wrong-policy.csv");assertThrows(IOException.class,()->run(config));
        config.set("conditional_covariance","fixed-null");config.set("conditional_cis_results",null);config.set("cis_conditioning","all");output(config,root,"fixed-all.csv");run(config);
        for(String[] row:results(root,"fixed-all.csv")){assertEquals("7",row[23]);assertEquals("true",row[27]);}
    }
    @Test void importedFixedCisRejectsMismatchedCovarianceEvidence(@TempDir Path root)throws Exception {
        var config=fixture(root);
        config.set("conditional_covariance","fixed-null");
        config.set("conditional_p","0.05");
        config.set("conditional_trans","false");
        config.set("conditional_cis","true");
        output(config,root,"cis.csv");
        run(config);

        Path audit=root.resolve("cis.csv.conditional.tsv");
        var lines=Files.readAllLines(audit);
        String[] evidence=lines.get(1).split("\\t",-1);
        assertTrue(Integer.parseInt(evidence[5])>0,"The imported trait needs a signal row");
        evidence[evidence.length-6]="-123456.75";
        lines.set(1,String.join("\t",evidence));
        Files.write(audit,lines);
        config.set("conditional_trans","true");
        config.set("conditional_cis","false");
        config.set("conditional_cis_results",root.resolve("cis.csv").toString());
        config.set("validate_only","true");
        output(config,root,"trans.csv");
        IOException failure=assertThrows(IOException.class,()->run(config));
        assertTrue(failure.getMessage().contains("covariance evidence"));
        assertFalse(Files.exists(root.resolve("trans.csv")));
    }
    private static List<String[]> results(Path root,String name)throws IOException {
        return Files.readAllLines(root.resolve(name)).stream().skip(1).map(QConditionalTransTest::fields).toList();
    }
    private static void output(QeQTLAnalysisConfig config,Path root,String name) {
        config.set("output_file",root.resolve(name).toString());
    }
    @Test void defaultSelectsTransConditionalOnCisAndMatchesExplicitDesign(@TempDir Path root)throws Exception {
        var config=fixture(root);
        run(config);
        var rows=results(root,"out.csv");
        assertEquals(5,rows.size());
        assertExplicitDesign(root,rows,false);
        var audit=Files.readAllLines(root.resolve("out.csv.conditional.tsv"));
        assertTrue(audit.get(0).contains("EligibleTransVariants"));
        assertTrue(audit.get(1).endsWith("\tunique\t1\t1\t"+SNP[1]));
        assertTrue(audit.get(2).startsWith("missing.1\t94\t"));
        assertTrue(audit.get(3).endsWith("\tunique\t0\t0\t"));
        assertEquals("",rows.stream().filter(r->r[1].equals("trans-only.1")).findFirst().orElseThrow()[12]);
    }
    @Test void partialRotationCachePreservesTheFullTransResultAndAudit(@TempDir Path root) throws Exception {
        var config = fixture(root);
        Path genotypes = root.resolve("g.csv");
        var lines = Files.readAllLines(genotypes);
        // Give the trans-only control independent effects on both sides of the cache limit.
        Path expression = root.resolve("y.csv");
        var traits = Files.readAllLines(expression);
        String[] response = fields(traits.get(3)), secondTrans = fields(lines.get(5));
        assertEquals("trans-only.1", response[0]);
        assertEquals(SNP[4], secondTrans[0]);
        for (int i = 1; i < response.length; i++) {
            response[i] = Double.toString(Double.parseDouble(response[i]) + 3 * Double.parseDouble(secondTrans[i]));
        }
        traits.set(3, String.join(",", response));
        Files.write(expression, traits);
        String cisAlias = lines.get(6).substring(lines.get(6).indexOf(','));
        var intervening = new ArrayList<String>();
        for (int i = 0; i < 1600; i++) {
            intervening.add("3:" + (1000 + i) + ":A:G" + cisAlias);
        }
        // The two independent trans predictors now fall on opposite sides of 1 MiB.
        lines.addAll(5, intervening);
        Files.write(genotypes, lines);
        config.set("genotype_block_rows", "32");
        config.set("conditional_covariance", "fixed-null");
        config.set("conditional_backward", "final");
        config.setNumThreads(1);

        output(config, root, "uncached.csv");
        config.set("conditional_cache_mb", "0");
        run(config);
        var expected = results(root, "uncached.csv");
        for (String signal : List.of(SNP[3], SNP[4])) {
            assertTrue(expected.stream().anyMatch(r -> r[0].equals(signal) && r[1].equals("trans-only.1")), signal);
        }
        for (String cacheMiB : List.of("1", "4")) {
            config.set("conditional_cache_mb", cacheMiB);
            String file = "cache-" + cacheMiB + ".csv";
            output(config, root, file);
            run(config);
            assertEquals(-1L, Files.mismatch(root.resolve("uncached.csv"), root.resolve(file)));
            assertEquals(-1L, Files.mismatch(root.resolve("uncached.csv.conditional.tsv"),
                    root.resolve(file + ".conditional.tsv")));
        }
    }
    @Test void threadedFixedCisPreservesTheFullTransResultAndAudit(@TempDir Path root)throws Exception {
        org.junit.jupiter.api.Assumptions.assumeTrue(Runtime.getRuntime().availableProcessors() >= 2);
        var config=fixture(root);
        var genotypes=root.resolve("g.csv");
        var template=Files.readAllLines(genotypes).get(4);
        var extra=new StringBuilder();
        for (int i=0;i<48;i++) {
            extra.append("3:").append(1000+i).append(":A:G").append(template.substring(template.indexOf(','))).append('\n');
        }
        Files.writeString(genotypes,extra,StandardOpenOption.APPEND);
        config.set("genotype_block_rows","32");
        config.set("conditional_covariance","fixed-null");
        config.set("conditional_backward","final");
        config.setNumThreads(1);
        config.set("conditional_trans","false");
        config.set("conditional_cis","true");
        output(config,root,"unique-cis.csv");
        run(config);
        config.set("conditional_trans","true");
        config.set("conditional_cis","false");
        config.set("cis_conditioning","unique");
        config.set("conditional_cis_results",root.resolve("unique-cis.csv").toString());
        output(config,root,"serial-trans.csv");
        run(config);
        Path serial=Path.of(config.getOutputFilename());
        byte[] result=Files.readAllBytes(serial), audit=Files.readAllBytes(Path.of(serial+".conditional.tsv"));
        assertTrue(Files.readAllLines(serial).size()>1);
        config.setNumThreads(4);
        Path threaded=root.resolve("threaded.csv");
        config.set("output_file",threaded.toString());
        run(config);
        assertArrayEquals(result,Files.readAllBytes(threaded));
        assertArrayEquals(audit,Files.readAllBytes(Path.of(threaded+".conditional.tsv")));
    }
    @Test void rowWorkerFailurePropagatesAndLaterTilesComplete() {
        try (var workers=QConditionalRowWorkers.open(4,null)) {
            assertEquals(1,workers.workersFor(7));
            assertEquals(Math.min(4,Runtime.getRuntime().availableProcessors()),workers.workersFor(64));
            var failure=assertThrows(ArithmeticException.class, () -> workers.forEach(64, row -> {
                if (row==20) throw new ArithmeticException("invalid row");
            }));
            assertEquals("invalid row",failure.getMessage());
            var counts=new java.util.concurrent.atomic.AtomicIntegerArray(73);
            workers.forEach(counts.length(),row -> counts.incrementAndGet(row));
            for (int row=0;row<counts.length();row++) assertEquals(1,counts.get(row));
        }
    }
    private void assertExplicitDesign(Path root,List<String[]> rows,boolean all)throws Exception {
        var d=QPooledPedigreeModelTest.data();
        List<String> lines=Files.readAllLines(root.resolve("g.csv"));
        for (String trait:List.of("full.1","missing.1")) {
            int[] mask=java.util.stream.IntStream.range(0,96)
                .filter(i->trait.equals("full.1") || (i!=7 && i!=52)).toArray();
            var yLine=Files.readAllLines(root.resolve("y.csv")).get(trait.equals("full.1")?1:2).split(",",-1);
            double[] y=Arrays.stream(mask).mapToDouble(i->Double.parseDouble(yLine[i+1])).toArray();
            for (String[] row:rows.stream().filter(v->v[1].equals(trait)).toList()) {
                int tested=Arrays.asList(SNP).indexOf(row[0]);
                assertTrue(tested==3 || tested==4);
                int other=tested==3?4:3;
                // Reconstruct a fresh pedigree model from the raw design, cis genotype and other trans signal.
                // This path does not use the conditional runner's nested geometry.
                int width=all?10:9;
                double[][] design=new double[96][width];
                String[] cis=fields(lines.get(1)), proxy=fields(lines.get(3)), trans=fields(lines.get(other+1)), candidate=fields(lines.get(tested+1));
                for (int i=0;i<96;i++) {
                    System.arraycopy(d.x()[i],0,design[i],0,7);
                    design[i][7]=Double.parseDouble(cis[i+1]);
                    if (all) design[i][8]=Double.parseDouble(proxy[i+1]);
                    design[i][width-1]=Double.parseDouble(trans[i+1]);
                }
                var independent=QPooledPedigreeModelTest.model(new QPooledPedigreeModelTest.Data(design,d.y(),d.g(),d.group(),d.ids())).geometry(mask);
                var fit=independent.fit(y);
                double[] rotated=independent.rotate(Arrays.stream(mask).mapToDouble(i->Double.parseDouble(candidate[i+1])).toArray());
                var reference=fit.score(rotated,fit.products(rotated));
                assertEquals(reference.log10P(),Double.parseDouble(row[7]),2e-6);
                assertEquals(reference.beta(),Double.parseDouble(row[4]),2e-7);
                assertEquals(reference.se(),Double.parseDouble(row[5]),2e-7);
                assertEquals(width,Integer.parseInt(row[17]));
                Set<String> expected=all?Set.of(SNP[0],SNP[1],SNP[2],SNP[other]):Set.of(SNP[1],SNP[other]);
                assertEquals(expected,Set.of(row[12].split(";")));
                assertEquals(tested==3?3:1.6,Double.parseDouble(row[18]),.20);
            }
        }
    }
    @Test void allHitsRetainAliasedIDsAndIndependentCisRank(@TempDir Path root)throws Exception {
        var config=fixture(root);
        config.set("cis_conditioning","all");
        config.set("conditional_backward","final");
        config.set("conditional_cache_mb","0");
        run(config);
        var rows=results(root,"out.csv");
        assertEquals(5,rows.size());
        assertExplicitDesign(root,rows,true);
        String expected=String.join(";",Arrays.copyOf(SNP,3));
        for (String[] row:rows) if (!row[1].equals("trans-only.1")) {
            assertTrue(row[12].startsWith(expected+";"));
            assertEquals(10,Integer.parseInt(row[17]));
            assertTrue(row[0].equals(SNP[3]) || row[0].equals(SNP[4]));
        }
        Path audit=root.resolve("out.csv.conditional.tsv");
        assertTrue(Files.readAllLines(audit).get(1).endsWith("\tall\t3\t2\t"+expected));
        assertTrue(Files.readString(audit).contains("phase:backward"));
        var original=Files.readAllBytes(root.resolve("out.csv"));
        config.set("resume","true"); run(config);
        assertArrayEquals(original,Files.readAllBytes(root.resolve("out.csv")));
        config.set("cis_hit_p","1e-60");
        assertThrows(IOException.class,()->run(config));
        config.set("resume","false"); output(config,root,"strict.csv");run(config);
        assertTrue(Files.readAllLines(root.resolve("strict.csv.conditional.tsv")).get(1).endsWith("\tall\t0\t0\t"));
    }
    @Test void reusesCisCsvAndAuditsCompletedEmptyTraitsAndRejectsMismatches(@TempDir Path root)throws Exception {
        var config=fixture(root);
        config.set("conditional_cis","true");config.set("conditional_trans","false");output(config,root,"cis.csv");run(config);
        config.set("conditional_cis","false");config.set("conditional_trans","true");output(config,root,"joint.csv");run(config);
        config.set("conditional_cis_results",root.resolve("cis.csv").toString());output(config,root,"reused.csv");
        config.set("validate_only","true");run(config);assertFalse(Files.exists(root.resolve("reused.csv")));
        config.set("validate_only","false");run(config);
        assertArrayEquals(Files.readAllBytes(root.resolve("joint.csv")),Files.readAllBytes(root.resolve("reused.csv")));
        Path audit=root.resolve("cis.csv.conditional.tsv");
        String original=Files.readString(audit);
        config.set("resume","true");Files.writeString(audit,original.replace("complete","limit-reached"));
        assertThrows(IOException.class,()->run(config));
        config.set("resume","false");config.set("validate_only","true");
        assertThrows(IOException.class,()->run(config));
        Files.writeString(audit,original.replaceAll("(?m)^trans-only\\.1\\t.*\\R?",""));
        assertThrows(IOException.class,()->run(config));
        Files.writeString(audit,original);
        Path cis=root.resolve("cis.csv");
        String csv=Files.readString(cis);
        Files.writeString(cis,csv.replace(SNP[1],SNP[3]));
        assertThrows(IOException.class,()->run(config));
        Files.writeString(cis,csv);
        Path traits=root.resolve("y.csv");
        List<String> phenotypes=Files.readAllLines(traits);
        phenotypes.set(1,phenotypes.get(1).replaceFirst("full\\.1,[^,]*,","full.1,,"));
        Files.write(traits,phenotypes);
        assertThrows(IOException.class,()->run(config));
        output(config,root,"cis.csv");
        assertThrows(IOException.class,()->run(config));
    }
    @Test void publicCliResolvesBothModesAndRelativeIniPaths(@TempDir Path root)throws Exception {
        var fixture=fixture(root);
        Path ini=root.resolve("pooled.ini");
        StringBuilder settings=new StringBuilder();
        fixture.asMap().forEach((k,v)->{
            if (!k.startsWith("ini.") && !k.startsWith("conditional_"))
                settings.append(k).append(" = ").append(v.replace(java.io.File.separatorChar, '/')).append('\n');
        });
        Files.writeString(ini,settings+"conditional_cis_results = previous.csv\n");
        var unique=QeQTLCommandLine.parse(new String[]{"--config",ini.toString(),"--conditional-trans"}).config();
        assertEquals("unique",unique.getCisConditioning());assertTrue(unique.getConditionalTrans());
        assertEquals(root.resolve("previous.csv"),Path.of(unique.getConditionalCisResultsFilename()).normalize());
        Files.writeString(ini,settings);
        var all=QeQTLCommandLine.parse(new String[]{"--config",ini.toString(),"--conditional-trans","--cis-conditioning","all","--cis-hit-p","1e-4"}).config();
        assertEquals("all",all.getCisConditioning());assertEquals(.0001,all.getCisHitP());
        run(all);
        assertTrue(Files.readAllLines(root.resolve("out.csv.conditional.tsv")).get(1).contains("\tall\t3\t2\t"));
    }
    @Test void aliasedCisHitsAcrossBatchesRetainTheSameModel(@TempDir Path root)throws Exception {
        var config=fixture(root);config.set("cis_conditioning","all");
        output(config,root,"baseline.csv");run(config);
        var baseline=results(root,"baseline.csv");
        Path genotypes=root.resolve("g.csv");var lines=Files.readAllLines(genotypes);
        String dosages=lines.get(1).substring(lines.get(1).indexOf(','));
        for(int i=0;i<130;i++)lines.add("1:"+(51+i)+":A:T"+dosages);
        Files.write(genotypes,lines);
        config.set("genotype_block_rows","130");output(config,root,"batched.csv");run(config);
        var actual=results(root,"batched.csv");assertEquals(baseline.size(),actual.size());
        for(int i=0;i<actual.size();i++) {
            assertEquals(baseline.get(i)[0],actual.get(i)[0]);assertEquals(baseline.get(i)[1],actual.get(i)[1]);
            for(int col:new int[]{4,5,6,7,18,19,20})
                assertEquals(Double.parseDouble(baseline.get(i)[col]),Double.parseDouble(actual.get(i)[col]),2e-6);
            assertEquals(baseline.get(i)[17],actual.get(i)[17]);
        }
        var audit=Files.readAllLines(root.resolve("batched.csv.conditional.tsv"));
        var header=Arrays.asList(audit.get(0).split("\t"));
        for(String line:audit.subList(1,audit.size())) {
            String[] row=line.split("\t",-1);if(row[0].equals("trans-only.1"))continue;
            assertEquals("133",row[header.indexOf("CisHits")]);
            assertEquals("2",row[header.indexOf("CisAddedRank")]);
            assertEquals(133,row[header.indexOf("FixedCisVariants")].split(";").length);
        }
    }
    @Test void pooledSkatAcceptsWindowSelectionAndRejectsMarginalSnpConditioning(@TempDir Path root)throws Exception {
        var config=fixture(root);config.set("analysis","skat");config.set("pooled_skat_maf_cutoffs","0.01");
        config.requireSupportedAnalysisModel();
        config.set("cis_conditioning","all");
        assertThrows(IllegalArgumentException.class,config::requireSupportedAnalysisModel);
        config=fixture(root);config.set("analysis","skat");config.set("pooled_skat_maf_cutoffs","0.01");
        config.set("conditional_trans","false");config.set("conditional_cis","true");
        config.requireSupportedAnalysisModel();
    }
    @Test void incompatibleOptionsAndUnfinishedOnDemandCisFail(@TempDir Path root)throws Exception {
        var config=fixture(root);
        config.set("conditional_cis","true");assertThrows(IllegalArgumentException.class,config::requireSupportedAnalysisModel);
        config.set("conditional_cis","false");config.set("cis_hit_p",".01");
        assertThrows(IllegalArgumentException.class,config::requireSupportedAnalysisModel);
        config.set("cis_conditioning","all");config.set("conditional_cis_results","file.csv");
        assertThrows(IllegalArgumentException.class,config::requireSupportedAnalysisModel);
        assertThrows(IllegalArgumentException.class,()->QeQTLCommandLine.parse(new String[]{"--conditional-trans"}));
        config=QPooledConditionalPipelineTest.config(root);config.set("conditional_trans","true");config.set("conditional_cis","false");
        config.set("conditional_max_signals","1");
        final var limited=config;
        assertThrows(IOException.class,()->run(limited));assertFalse(Files.exists(root.resolve("out.csv")));
    }
}
