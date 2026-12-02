/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.*;
import gov.nih.eqtl.io.QMatrixRowSource.Block;
import gov.nih.eqtl.settest.*;
import gov.nih.eqtl.settest.QVariantSetTable.*;
import gov.nih.gpu.*;
import gov.nih.gpu.cpu.CpuBackend;
import gov.nih.gpu.cuda.CudaGpuBackend;
import gov.nih.gpu.opencl.JoclGpuBackend;
import gov.nih.jama.Matrix;
import java.nio.file.*;
import java.io.IOException;
import java.util.*;
import java.util.stream.IntStream;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;

class QPooledSkatTest {
    @Test void scalarDenseGls() throws Exception { compare(null); }
    @Test void cpuDenseGls() throws Exception { compare(new CpuBackend()); }
    @Test void cudaDenseGls() throws Exception { compare(new CudaGpuBackend()); }
    @Test void openClDenseGls() throws Exception { compare(new JoclGpuBackend()); }

    private void compare(GpuBackend backend) throws Exception {
        var data=QPooledPedigreeModelTest.data();
        int[] mask=IntStream.range(0,96).filter(i->i!=9 && i!=52).toArray();
        var y=Arrays.stream(mask).mapToDouble(i->data.y()[i]).toArray();
        var fit=QPooledPedigreeModelTest.model(data).geometry(mask).fit(y);
        var pedigree=QMixedModel.readPedigree(QPooledPedigreeModelTest.ROOT.resolve("pedigree.tsv"));
        double[][] v=new double[mask.length][mask.length];
        for (int i=0;i<v.length;i++) for (int j=0;j<v.length;j++) {
            int a=mask[i], b=mask[j];
            if (i==j) v[i][i]=fit.variance[fit.geometry.names.indexOf("residual:"+data.group()[a])];
            if (data.group()[a].equals("FHS") && data.group()[b].equals("FHS"))
                v[i][j]+=fit.variance[0]*pedigree.relationship(data.ids()[a],data.ids()[b]);
        }
        Matrix vi=new Matrix(v).inverse();
        Matrix x=new Matrix(Arrays.stream(mask).mapToObj(i->data.x()[i]).toArray(double[][]::new));
        Matrix vx=vi.times(x);
        Matrix p=vi.minus(vx.times(x.transpose().times(vx).inverse()).times(vx.transpose()));
        String[] ids={"1:100:A:G","1:101:C:G","1:102:G:T","1:103:T:C","1:104:G:C"};
        double[][] g=new double[5][96];g[0][1]=1;g[1][1]=1;g[2][12]=1;g[2][3]=1;
        g[3][13]=1;g[3][7]=Double.NaN;g[4][52]=1;
        List<Entry> entries=new ArrayList<>();
        for (int i=0;i<g.length;i++) {
            var alleles=ids[i].split(":");
            entries.add(new Entry("w",ids[i],alleles[2],alleles[3],i==3?alleles[2]:alleles[3],1+i,i+1));
        }
        var set=new SetDefinition("w",entries);var block=new Block(0,ids,g);
        // Aligned frequency is fixed before masking; exact equality (2/192) is excluded.
        var policy=QSetTestPolicy.unfiltered(QMissingValuePolicy.MEAN);
        GpuContext[] contexts=null;
        if (backend!=null) {
            List<GpuDevice> devices;
            try { devices=new GpuRuntime(backend).getGpuDevices(true,true); }
            catch (RuntimeException|LinkageError e) { Assumptions.abort("Unavailable: "+e);return; }
            Assumptions.assumeFalse(devices.isEmpty());
            contexts=new GpuContext[]{devices.get(0).openContext()};
        }
        try(var ops=new QSetMatrixOperations(contexts)) {
            var tile=new QPooledSkatTile(List.of(set),block,fit,policy,.1,true,ops);
            for (double ceiling:new double[]{2./192,.1}) {
                var actual=tile.test(set,ceiling,null);
                int[] keep=ceiling==.1?new int[]{0,1,2,3}:new int[]{0,1,3};
                assertEquals(keep.length,actual.included().size());assertEquals(keep.length-1,actual.patterns());
                double[][] z=new double[mask.length][keep.length];
                for (int j=0;j<keep.length;j++) {
                    int k=keep[j];double observed=1./(mask.length-1);
                    for(int i=0;i<mask.length;i++){
                        double dose=g[k][mask[i]];
                        if(Double.isNaN(dose))dose=observed;
                        z[i][j]=(1+k)*(k==3?2-dose:dose);
                    }
                }
                Matrix gt=new Matrix(z).transpose();
                Matrix gp=gt.times(p);
                var expected=new QSetScoreDistribution(gp.times(gt.transpose()).getArray())
                    .skat(gp.times(new Matrix(y,y.length)).getColumnPackedCopy());
                assertEquals(expected.p(),actual.result().p(),1e-9*expected.p());
                assertEquals(expected.statistic(),actual.result().statistic()/fit.responseScale/fit.responseScale,1e-9);
                var direct=new QPooledSkatTile(List.of(set),block,fit,policy,ceiling,false,ops).test(set,ceiling,null);
                assertEquals(keep.length,direct.patterns());assertEquals(expected.p(),direct.result().p(),1e-9*expected.p());
            }
        } finally { if(contexts!=null) contexts[0].close(); }
    }

    @Test void normalEntryPointSharesNullAndRejectsIncompatibleResume(@TempDir Path dir)throws Exception {
        var data=QPooledPedigreeModelTest.data();
        String header="ID,"+String.join(",",data.ids())+"\n";
        StringBuilder g=new StringBuilder(header);
        for(int k=0;k<4;k++){
            g.append("1:").append(10+k*3).append(":A:C");
            for(int i=0;i<96;i++)g.append(',').append(i==k/2?1:0);
            g.append('\n');
        }
        Files.writeString(dir.resolve("g.csv"),g);
        Files.writeString(dir.resolve("y.csv"),header+"trait,"+String.join(",",Arrays.stream(data.y()).mapToObj(Double::toString).toList())+"\n");
        var args=new ArrayList<>(List.of("--genotype",dir.resolve("g.csv").toString(),"--expression",dir.resolve("y.csv").toString(),
            "--covariates",QPooledPedigreeModelTest.ROOT.resolve("data.csv").toString(),"--output",dir.resolve("out.csv").toString(),
            "--genotype-id-column","ID","--expression-id-column","ID","--fixed-covariates","WHI,CARDIA,x,FHS_batch,WHI_x2,CARDIA_year2",
            "--pedigree",QPooledPedigreeModelTest.ROOT.resolve("pedigree.tsv").toString(),"--mixed-null-fitter","pedigree-block","--residual-group-column","Group",
            "--pedigree-group","FHS","--reml-max-iterations","1000","--keep-checkpoints","--analysis","skat","--window-size","10","--window-stride","5",
            "--pooled-skat-maf-cutoffs","0.002,0.01","--set-degenerate","skip","--mixed-null-cache-dir",dir.resolve("nulls").toString()));
        var singleArgs=new ArrayList<>(args.subList(0,args.indexOf("--analysis")));
        singleArgs.set(singleArgs.indexOf("--output")+1,dir.resolve("single.csv").toString());
        singleArgs.addAll(List.of("--mixed-null-cache-dir",dir.resolve("nulls").toString()));
        run(QeQTLCommandLine.parse(singleArgs.toArray(String[]::new)).config());
        Path savedNull;
        try(var files=Files.walk(dir.resolve("nulls"))){
            savedNull=files.filter(path->path.toString().endsWith(".qnull")).findFirst().orElseThrow();
        }
        byte[] originalNull=Files.readAllBytes(savedNull);
        var originalTime=Files.getLastModifiedTime(savedNull);
        var config=QeQTLCommandLine.parse(args.toArray(String[]::new)).config();
        run(config);
        assertArrayEquals(originalNull,Files.readAllBytes(savedNull));
        assertEquals(originalTime,Files.getLastModifiedTime(savedNull));
        byte[] result=Files.readAllBytes(dir.resolve("out.csv")),audit=Files.readAllBytes(dir.resolve("out.csv.sets.tsv"));
        assertTrue(new String(audit).contains("skipped-degenerate"));
        config.set("resume","true");run(config);assertArrayEquals(result,Files.readAllBytes(dir.resolve("out.csv")));
        assertArrayEquals(audit,Files.readAllBytes(dir.resolve("out.csv.sets.tsv")));
        config.set("pooled_skat_maf_cutoffs","0.003,0.01");assertThrows(IOException.class,()->run(config));
        config.set("resume","false");config.set("output_file",dir.resolve("direct.csv").toString());
        config.set("pooled_skat_schedule","direct");config.set("pooled_skat_maf_cutoffs","0.002,0.01");
        run(config);
        try(var files=Files.walk(dir.resolve("nulls"))){assertEquals(1L,files.filter(p->p.toString().endsWith(".qnull")).count());}
    }
    private void run(QeQTLAnalysisConfig c)throws Exception {
        QeQTLAnalysis.config=c;QeQTLAnalysis.profiler=new QeQTLProfiler(false);QeQTLAnalysis.gpuPrecision=GpuPrecision.FP64;
        try(var ctx=new CpuBackend().discoverGpuDevices().get(0).openContext()) {
            QeQTLAnalysis.mContexts=new GpuContext[]{ctx};
            QeQTLAnalysis.runMatrixAnalysis(new QeQTLAnalysis(),c.getGenotypeFilename(),c.getExpressionFilename(),c.getCovariateFilename(),c.getFixedCovariates(),null,"none",Double.NaN,0,true,16,1,"csv");
        } finally { QeQTLAnalysis.config=null;QeQTLAnalysis.mContexts=null; }
    }
}
