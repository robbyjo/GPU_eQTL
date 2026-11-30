/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.Assumptions;
import gov.nih.gpu.*;

class QPooledConditionalTest {
    @Test void appendedDesignMatchesIndependentFreshConstruction() throws Exception {
        var d=QPooledPedigreeModelTest.data();var model=QPooledPedigreeModelTest.model(d);
        int[] mask=java.util.stream.IntStream.range(0,96).filter(i->i!=7&&i!=52).toArray();
        var baseline=model.geometry(mask);long relationships=model.relationshipEvaluations();
        double[] g=Arrays.stream(mask).mapToDouble(i->d.g()[i]).toArray();
        var conditioned=baseline.conditioned(new double[][]{g});
        assertEquals(relationships,model.relationshipEvaluations());
        double[][] design=new double[96][8];for(int i=0;i<96;i++){System.arraycopy(d.x()[i],0,design[i],0,7);design[i][7]=d.g()[i];}
        var fresh=QPooledPedigreeModelTest.model(new QPooledPedigreeModelTest.Data(design,d.y(),d.g(),d.group(),d.ids())).geometry(mask);
        double[] y=Arrays.stream(mask).mapToDouble(i->d.y()[i]).toArray();
        var a=conditioned.fit(y);var b=fresh.fit(y);
        assertEquals(8,conditioned.p);assertArrayEquals(b.variance,a.variance,2e-7);assertEquals(b.logLik,a.logLik,2e-7);
        assertArrayEquals(fresh.rotate(g),conditioned.rotate(g),1e-13);
        assertThrows(QPooledPedigreeModel.Unestimable.class,()->baseline.conditioned(new double[][]{g,g}));
        assertThrows(IllegalArgumentException.class,()->baseline.conditioned(new double[][]{new double[1]}));
        assertSame(baseline,model.geometry(mask));
    }
    @Test void twoSignalsSurviveAndPerfectAliasDoesNot(@TempDir Path directory)throws Exception {
        var d=QPooledPedigreeModelTest.data();var geometry=QPooledPedigreeModelTest.model(d).geometry(java.util.stream.IntStream.range(0,96).toArray());
        Random random=new Random(20261130);double[][] g=new double[4][96];double[] y=new double[96];
        for(int i=0;i<96;i++){g[0][i]=random.nextInt(3);g[1][i]=random.nextInt(3);g[2][i]=g[0][i];g[3][i]=1;y[i]=3*g[0][i]+2*g[1][i]+.3*d.y()[i];}
        String[] ids={"1:100:A:G","1:200:A:C","1:101:A:G","1:300:A:T"};
        var locus=QPooledConditionalRunner.memoryLocus(ids,g,geometry);
        var selected=QPooledConditionalRunner.select("synthetic",geometry,y,locus,-7.301029995663981,20,null,directory);
        assertEquals("complete",selected.status());assertEquals(2,selected.selected().size());
        assertTrue(selected.selected().contains(0));assertTrue(selected.selected().contains(1));
        assertTrue(selected.remainingLog10P()>-7.301029995663981);
        assertEquals(2,selected.finalTests().size());
        for(var hit:selected.finalTests())assertTrue(hit.association().log10P()<=-7.301029995663981);
        double[][] joint=QPooledConditionalRunner.jointEffects(geometry,y,locus,selected);
        assertEquals(3,joint[0][0],.15);assertEquals(2,joint[1][0],.15);
        for(double[] estimate:joint){assertTrue(estimate[1]>0);assertTrue(estimate[2]<-7);}
        // Independent dense V inverse and GLS, without the production block rotations/projections.
        var pedigree=QMixedModel.readPedigree(QPooledPedigreeModelTest.ROOT.resolve("pedigree.tsv"));
        var full=selected.jointFit();var inverse=new gov.nih.jama.Matrix(covariance(full,d,pedigree)).inverse();
        var design=new gov.nih.jama.Matrix(96,9);for(int i=0;i<96;i++){for(int j=0;j<7;j++)design.set(i,j,d.x()[i][j]);design.set(i,7,g[0][i]);design.set(i,8,g[1][i]);}
        var cov=design.transpose().times(inverse).times(design).inverse();
        var beta=cov.times(design.transpose()).times(inverse).times(new gov.nih.jama.Matrix(y,96));
        for(int j=0;j<2;j++){assertEquals(beta.get(7+j,0),joint[j][0],2e-7);assertEquals(Math.sqrt(cov.get(7+j,7+j)),joint[j][1],2e-7);}
        for(var hit:selected.finalTests()) {
            int other=hit.row()==0?1:0;var reducedDesign=new gov.nih.jama.Matrix(96,8);
            for(int i=0;i<96;i++){for(int j=0;j<7;j++)reducedDesign.set(i,j,d.x()[i][j]);reducedDesign.set(i,7,g[other][i]);}
            var vi=new gov.nih.jama.Matrix(covariance(hit.fit(),d,pedigree)).inverse();var z=reducedDesign;
            var p=vi.minus(vi.times(z).times(z.transpose().times(vi).times(z).inverse()).times(z.transpose()).times(vi));
            var genotype=new gov.nih.jama.Matrix(g[hit.row()],96);double u=genotype.transpose().times(p).times(new gov.nih.jama.Matrix(y,96)).get(0,0),information=genotype.transpose().times(p).times(genotype).get(0,0);
            assertEquals(u/information,hit.association().beta(),2e-7);assertEquals(1/Math.sqrt(information),hit.association().se(),2e-7);assertEquals(u*u/information,hit.association().statistic(),2e-6);
        }
        var resumed=QPooledConditionalRunner.select("synthetic",geometry,y,locus,-7.301029995663981,20,null,directory);
        assertEquals(selected.selected(),resumed.selected());assertEquals(selected.trace(),resumed.trace());
        assertTrue(resumed.jointFit().reused);
        var rebuilt=QPooledConditionalRunner.select("synthetic",geometry,y,locus,-7.301029995663981,20,null,directory,true);
        assertFalse(rebuilt.jointFit().reused);assertEquals(selected.selected(),rebuilt.selected());
        assertArrayEquals(selected.jointFit().variance,rebuilt.jointFit().variance,0);
        assertTrue(QPooledConditionalRunner.select("synthetic",geometry,y,locus,-7.301029995663981,20,null,directory).jointFit().reused);
        var phased=QPooledConditionalRunner.select("synthetic",geometry,y,locus,-7.301029995663981,20,null,directory,false,QPooledConditionalRunner.BackwardPass.FINAL);
        assertEquals(selected.selected(),phased.selected());
        assertEquals(selected.remainingLog10P(),phased.remainingLog10P(),0);
        assertTrue(phased.trace().contains("phase:backward"));
        for(int i=0;i<selected.finalTests().size();i++) {
            assertEquals(selected.finalTests().get(i).association(),phased.finalTests().get(i).association());
        }
        double[][] phasedJoint=QPooledConditionalRunner.jointEffects(geometry,y,locus,phased);
        for(int i=0;i<joint.length;i++)assertArrayEquals(joint[i],phasedJoint[i],0);
    }
    private static double[][] covariance(QPooledPedigreeModel.Fit fit,QPooledPedigreeModelTest.Data d,org.jlinalg.pedigree.Pedigree pedigree) {
        double[][] v=new double[96][96];
        for(int i=0;i<96;i++)for(int j=0;j<96;j++) {
            if(d.group()[i].equals("FHS")&&d.group()[j].equals("FHS"))v[i][j]=fit.variance[0]*pedigree.relationship(d.ids()[i],d.ids()[j]);
            if(i==j)v[i][j]+=fit.variance[fit.geometry.names.indexOf("residual:"+d.group()[i])];
        }
        return v;
    }
    @Test void capsAndEmptyResultsAreExplicit(@TempDir Path directory)throws Exception {
        var d=QPooledPedigreeModelTest.data();var geometry=QPooledPedigreeModelTest.model(d).geometry(java.util.stream.IntStream.range(0,96).toArray());
        Random random=new Random(782);double[][] g=new double[2][96];double[] y=new double[96];
        for(int i=0;i<96;i++){g[0][i]=random.nextInt(3);g[1][i]=random.nextInt(3);y[i]=3*g[0][i]+2*g[1][i]+.3*d.y()[i];}
        var locus=QPooledConditionalRunner.memoryLocus(new String[]{"1:100:A:G","1:200:A:C"},g,geometry);
        var capped=QPooledConditionalRunner.select("cap",geometry,y,locus,-7.301029995663981,1,null,directory);
        assertEquals("limit-reached",capped.status());assertEquals(1,capped.selected().size());
        var empty=QPooledConditionalRunner.select("null",geometry,d.y(),locus,-100,20,null,directory);
        assertEquals("complete",empty.status());assertTrue(empty.selected().isEmpty());
    }
    @Test void conditionalSettingsAreExplicitAndValidated()throws Exception {
        for(String[] args:List.of(new String[]{"--conditional-cis"},new String[]{"--conditional-p","0"},new String[]{"--conditional-max-signals","0"},new String[]{"--conditional-cache-mb","-1"},new String[]{"--conditional-backward","final"}))
            assertThrows(IllegalArgumentException.class,()->QeQTLCommandLine.parse(args));
        var invalid=new QeQTLAnalysisConfig(Map.of("conditional_cis","treu"));
        assertThrows(IllegalArgumentException.class,invalid::requireSupportedAnalysisModel);
        assertEquals("every-step",new QeQTLAnalysisConfig(Map.of()).getConditionalBackward());
        assertEquals("final",new QeQTLAnalysisConfig(Map.of("conditional_backward","FINAL")).getConditionalBackward());
        assertThrows(IllegalArgumentException.class,()->new QeQTLAnalysisConfig(Map.of("conditional_backward","sometimes")).getConditionalBackward());
    }
    @Test void finalBackwardNeedsFewerFitsForMultipleSurvivingSignals()throws Exception {
        var d=QPooledPedigreeModelTest.data();var geometry=QPooledPedigreeModelTest.model(d).geometry(java.util.stream.IntStream.range(0,96).toArray());
        Random random=new Random(20261201);int k=6;double[][] g=new double[k][96];double[] y=new double[96];String[] ids=new String[k];
        for(int a=0;a<k;a++){ids[a]="1:"+(100+a)+":A:G";for(int i=0;i<96;i++)g[a][i]=random.nextInt(3);}
        for(int i=0;i<96;i++){y[i]=.03*d.y()[i];for(int a=0;a<k;a++)y[i]+=Math.scalb(1,k-a)*g[a][i];}
        var locus=QPooledConditionalRunner.memoryLocus(ids,g,geometry);
        var every=QPooledConditionalRunner.select("multiple",geometry,y,locus,-7.301029995663981,20,null,null);
        var phased=QPooledConditionalRunner.select("multiple",geometry,y,locus,-7.301029995663981,20,null,null,false,QPooledConditionalRunner.BackwardPass.FINAL);
        assertEquals("complete",phased.status());assertEquals(k,phased.selected().size());assertEquals(every.selected(),phased.selected());
        assertTrue(phased.fits()<every.fits(),"Final refinement should remove repeated intermediate backward refits");
        assertTrue(phased.fits()<=2*k+2);assertEquals(every.scans(),phased.scans());
        for(var hit:phased.finalTests())assertTrue(hit.association().log10P()<=-7.301029995663981);
        System.out.println("CONDITIONAL_SCHEDULE_FITS signals="+k+" every_step="+every.fits()+" final="+phased.fits());
    }
    @Test void finalBackwardRemovesProxyAndRescans()throws Exception {
        var d=QPooledPedigreeModelTest.data();var geometry=QPooledPedigreeModelTest.model(d).geometry(java.util.stream.IntStream.range(0,96).toArray());
        Random random=new Random(20261202);double[][] g=new double[3][96];double[] y=new double[96];
        for(int i=0;i<96;i++){g[1][i]=random.nextInt(3);g[2][i]=random.nextInt(3);g[0][i]=g[1][i]+g[2][i]+.6*random.nextGaussian();y[i]=3*(g[1][i]+g[2][i])+.05*random.nextGaussian();}
        var locus=QPooledConditionalRunner.memoryLocus(new String[]{"proxy","signal-1","signal-2"},g,geometry);
        var result=QPooledConditionalRunner.select("proxy-removal",geometry,y,locus,-3,20,null,null,false,QPooledConditionalRunner.BackwardPass.FINAL);
        assertEquals("complete",result.status());assertEquals(List.of(1,2),result.selected());
        assertTrue(result.trace().startsWith("add:proxy:"));assertTrue(result.trace().contains("remove:proxy:"));
        assertTrue(result.remainingLog10P()>-3);assertTrue(result.scans()>=5);
        for(var hit:result.finalTests())assertTrue(hit.association().log10P()<=-3);
        var capped=QPooledConditionalRunner.select("proxy-cap",geometry,y,locus,-3,1,null,null,false,QPooledConditionalRunner.BackwardPass.FINAL);
        assertEquals("limit-reached",capped.status());assertTrue(capped.remainingLog10P()<=-3);
    }
    @Test void conditionalCudaProductsMatchScalar()throws Exception{checkBackend(new gov.nih.gpu.cuda.CudaGpuBackend());}
    @Test void conditionalOpenClProductsMatchScalar()throws Exception{checkBackend(new gov.nih.gpu.opencl.JoclGpuBackend());}
    @Test void conditionalNativeCpuProductsMatchScalar()throws Exception{checkBackend(new gov.nih.gpu.cpu.CpuBackend());}
    private void checkBackend(GpuBackend backend)throws Exception {
        List<GpuDevice> devices;
        try{devices=new GpuRuntime(backend).getGpuDevices(true,true);}catch(RuntimeException|LinkageError error){Assumptions.abort("Runtime unavailable: "+error);return;}
        Assumptions.assumeFalse(devices.isEmpty(),"No eligible backend");var d=QPooledPedigreeModelTest.data();
        var baseline=QPooledPedigreeModelTest.model(d).geometry(java.util.stream.IntStream.range(0,96).toArray());
        try(var pool=new GpuContextPool(new GpuContext[]{devices.get(0).openContext()})) {
            QPooledScoreRunner.compile(pool);
            for(int terms:new int[]{1,9}) {
                double[][] condition=new double[terms][96];for(int j=0;j<terms;j++)for(int i=0;i<96;i++)condition[j][i]=Math.sin((i+1)*(j+1)*.613);
                var geometry=baseline.conditioned(condition);var fit=geometry.fit(d.y());double[][] g=new double[17][96];
                for(int j=0;j<17;j++)for(int i=0;i<96;i++)g[j][i]=Math.cos((i+1)*(j+1)*.317);
                g=geometry.rotateRows(g);var actual=QPooledScoreRunner.products(g,fit,pool);
                for(int j=0;j<17;j++){assertArrayEquals(fit.products(g[j]),actual[j],2e-9);assertEquals(fit.score(g[j],fit.products(g[j])).log10P(),fit.score(g[j],actual[j]).log10P(),2e-8);}
            }
            System.out.println("CONDITIONAL_PRODUCTS_PASS "+backend.getName()+" "+devices.get(0).getName()+" driver="+devices.get(0).getDriverVersion());
        }
    }
}
