/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import gov.nih.gpu.*;
import gov.nih.gpu.cpu.CpuBackend;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class QPooledConditionalPipelineTest {
    @Test void selectedSignalsAuditStreamingAndResumeAreStable(@TempDir Path root)throws Exception {
        var config=config(root);run(config);
        var invalid=new QeQTLAnalysisConfig(config.asMap());invalid.set("threshold","pval 1e-4");assertThrows(IllegalArgumentException.class,invalid::requireSupportedAnalysisModel);
        invalid=new QeQTLAnalysisConfig(config.asMap());invalid.set("precision","fp32");assertThrows(IllegalArgumentException.class,invalid::requireSupportedAnalysisModel);
        invalid=new QeQTLAnalysisConfig(config.asMap());invalid.set("mixed_trait_batch_size","2");assertThrows(IllegalArgumentException.class,invalid::requireSupportedAnalysisModel);
        Path output=root.resolve("out.csv"),audit=Path.of(output+".conditional.tsv");
        byte[] original=Files.readAllBytes(output),originalAudit=Files.readAllBytes(audit);
        var lines=Files.readAllLines(output);assertEquals(5,lines.size());assertTrue(lines.get(1).contains("conditional-pedigree-block-score"));
        assertFalse(lines.stream().anyMatch(s->s.startsWith("\"2:")));assertFalse(lines.stream().anyMatch(s->s.startsWith("\"1:101:")));
        assertTrue(Files.readAllLines(audit).get(2).contains("\t94\t"));
        config.set("resume","true");run(config);assertArrayEquals(original,Files.readAllBytes(output));assertArrayEquals(originalAudit,Files.readAllBytes(audit));
        config.set("conditional_p","1e-6");assertThrows(java.io.IOException.class,()->run(config));assertArrayEquals(original,Files.readAllBytes(output));
        config.set("conditional_p","5e-8");config.set("resume","false");config.set("output_file",root.resolve("stream.csv").toString());config.set("conditional_cache_mb","0");run(config);
        assertArrayEquals(original,Files.readAllBytes(root.resolve("stream.csv")));
        Files.writeString(root.resolve("requested.txt"),"unknown.1\n");config.set("conditional_traits",root.resolve("requested.txt").toString());config.set("output_file",root.resolve("unknown.csv").toString());
        assertThrows(java.io.IOException.class,()->run(config));assertFalse(Files.exists(root.resolve("unknown.csv")));
    }
    @Test void validateOnlyChecksRequestedTraitsWithoutAnalysisState(@TempDir Path root)throws Exception {
        var config=config(root);config.set("validate_only","true");
        Path requested=root.resolve("requested.txt");config.set("conditional_traits",requested.toString());
        assertThrows(java.io.IOException.class,()->run(config));
        for(String invalid:List.of("", "\n", "full.1\nfull.1\n", "unknown.1\n")) {
            Files.writeString(requested,invalid);
            assertThrows(java.io.IOException.class,()->run(config),invalid);
        }
        Files.writeString(requested,"missing.1\n");run(config);
        assertFalse(Files.exists(root.resolve("out.csv")));
        assertFalse(Files.exists(root.resolve("out.csv.conditional-checkpoint")));
        assertFalse(Files.exists(root.resolve("out.csv.conditional-cache")));
    }
    @Test void finalBackwardHasOwnCheckpointAndStableStreaming(@TempDir Path root)throws Exception {
        var config=config(root);config.set("conditional_backward","final");run(config);
        Path output=root.resolve("out.csv"),audit=Path.of(output+".conditional.tsv");
        byte[] rows=Files.readAllBytes(output),audits=Files.readAllBytes(audit);
        assertTrue(Files.readString(audit).contains("phase:backward"));assertEquals(5,Files.readAllLines(output).size());
        config.set("resume","true");run(config);assertArrayEquals(rows,Files.readAllBytes(output));assertArrayEquals(audits,Files.readAllBytes(audit));
        config.set("conditional_backward","every-step");assertThrows(java.io.IOException.class,()->run(config));assertArrayEquals(rows,Files.readAllBytes(output));
        config.set("conditional_backward","final");config.set("resume","false");config.set("conditional_cache_mb","0");config.set("output_file",root.resolve("final-stream.csv").toString());run(config);
        assertArrayEquals(rows,Files.readAllBytes(root.resolve("final-stream.csv")));assertArrayEquals(audits,Files.readAllBytes(root.resolve("final-stream.csv.conditional.tsv")));
    }
    private QeQTLAnalysisConfig config(Path root)throws Exception {
        var d=QPooledPedigreeModelTest.data();StringBuilder g=new StringBuilder("ID"),y=new StringBuilder("ID");
        for(String id:d.ids()){g.append(',').append(id);y.append(',').append(id);}
        double[][] predictors=new double[4][96];Random random=new Random(20261130);
        for(int i=0;i<96;i++){predictors[0][i]=random.nextInt(3);predictors[1][i]=random.nextInt(3);predictors[2][i]=predictors[0][i];predictors[3][i]=1;}
        String[] names={"1:100:A:G","1:200:A:C","1:101:A:G","2:100:G:C"};
        for(int a=0;a<predictors.length;a++){g.append('\n').append(names[a]);for(double v:predictors[a])g.append(',').append(v);}
        for(String name:List.of("full.1","missing.1")){y.append('\n').append(name);for(int i=0;i<96;i++){y.append(',');if(name.equals("missing.1")&&(i==7||i==52))continue;y.append(3*predictors[0][i]+2*predictors[1][i]+.3*d.y()[i]);}}
        Files.writeString(root.resolve("g.csv"),g.append('\n'));Files.writeString(root.resolve("y.csv"),y.append('\n'));
        Files.writeString(root.resolve("pos.tsv"),"ID\tCHROM\tPOS\nfull.1\t1\t150\nmissing.1\t1\t150\n");
        var args=new ArrayList<>(List.of("--conditional-cis","--genotype",root.resolve("g.csv").toString(),"--expression",root.resolve("y.csv").toString(),"--output",root.resolve("out.csv").toString(),"--covariates",QPooledPedigreeModelTest.ROOT.resolve("data.csv").toAbsolutePath().toString(),"--genotype-id-column","ID","--expression-id-column","ID","--fixed-covariates","WHI,CARDIA,x,FHS_batch,WHI_x2,CARDIA_year2","--pedigree",QPooledPedigreeModelTest.ROOT.resolve("pedigree.tsv").toAbsolutePath().toString(),"--mixed-model","score","--mixed-null-fitter","pedigree-block","--residual-group-column","Group","--pedigree-group","FHS","--trait-missing","pattern","--predictor-missing","error","--reml-max-iterations","1000","--trait-positions",root.resolve("pos.tsv").toString(),"--mixed-cis-window","100","--keep-checkpoints","--genotype-block-rows","2"));
        return QeQTLCommandLine.parse(args.toArray(String[]::new)).config();
    }
    private void run(QeQTLAnalysisConfig config)throws Exception {
        QeQTLAnalysis.config=config;QeQTLAnalysis.profiler=new QeQTLProfiler(false);QeQTLAnalysis.gpuPrecision=GpuPrecision.FP64;
        try(var context=new CpuBackend().discoverGpuDevices().get(0).openContext()) {
            QeQTLAnalysis.mContexts=new GpuContext[]{context};QeQTLAnalysis.runMatrixAnalysis(new QeQTLAnalysis(),config.getGenotypeFilename(),config.getExpressionFilename(),config.getCovariateFilename(),config.getFixedCovariates(),null,"none",Double.NaN,0,true,16,1,"csv");
        }finally{QeQTLAnalysis.config=null;QeQTLAnalysis.mContexts=null;}
    }
}
