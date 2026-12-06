/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import gov.nih.gpu.*;
import gov.nih.jama.Matrix;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;

class QPooledConditionalFixedCovarianceTest {
    private static final int[] MASK=java.util.stream.IntStream.range(0,96).toArray();
    private static Matrix inverseSPD(Matrix a){
        // Independent scalar Cholesky and triangular solves; production uses
        // pedigree rotations, weighted QR and native/Java spectral algebra.
        int n=a.getRowDimension();double[][] l=new double[n][n],values=new double[n][n];
        for(int i=0;i<n;i++)for(int j=0;j<=i;j++){
            double value=(a.get(i,j)+a.get(j,i))*.5;
            for(int k=0;k<j;k++)value-=l[i][k]*l[j][k];
            if(i==j){assertTrue(value>0);l[i][j]=Math.sqrt(value);}else l[i][j]=value/l[j][j];
        }
        for(int column=0;column<n;column++){
            double[] x=new double[n];x[column]=1;
            for(int i=0;i<n;i++){for(int j=0;j<i;j++)x[i]-=l[i][j]*x[j];x[i]/=l[i][i];}
            for(int i=n-1;i>=0;i--){for(int j=i+1;j<n;j++)x[i]-=l[j][i]*x[j];x[i]/=l[i][i];}
            for(int i=0;i<n;i++)values[i][column]=x[i];
        }
        var inverse=new Matrix(values);
        assertTrue(a.times(inverse).minus(Matrix.identity(a.getRowDimension(),a.getRowDimension())).normInf()<1e-10);
        return inverse;
    }
    private record Basis(double[][] q,double logR){}
    private static Basis orthogonalCovariates(double[][] x,int[] mask){
        // Independent two-pass modified Gram-Schmidt keeps the dense oracle's
        // normal equations well conditioned despite the original covariate units.
        double[][] q=new double[mask.length][7];double logR=0;
        for(int j=0;j<7;j++){
            double[] column=new double[mask.length];for(int i=0;i<mask.length;i++)column[i]=x[mask[i]][j];
            for(int pass=0;pass<2;pass++)for(int a=0;a<j;a++){double dot=0;for(int i=0;i<mask.length;i++)dot+=q[i][a]*column[i];for(int i=0;i<mask.length;i++)column[i]-=dot*q[i][a];}
            double norm=0;for(double value:column)norm+=value*value;norm=Math.sqrt(norm);assertTrue(norm>0);logR+=Math.log(norm);
            for(int i=0;i<mask.length;i++)q[i][j]=column[i]/norm;
        }
        return new Basis(q,logR);
    }
    private static Matrix covariance(QPooledPedigreeModel.Fit fit,QPooledPedigreeModelTest.Data d)throws Exception {
        var pedigree=QMixedModel.readPedigree(QPooledPedigreeModelTest.ROOT.resolve("pedigree.tsv"));
        int[] mask=fit.geometry.mask;double[][] v=new double[mask.length][mask.length];
        for(int i=0;i<mask.length;i++)for(int j=0;j<mask.length;j++) {
            int a=mask[i],b=mask[j];
            if(d.group()[a].equals("FHS")&&d.group()[b].equals("FHS"))v[i][j]=fit.variance[0]*pedigree.relationship(d.ids()[a],d.ids()[b]);
            if(i==j)v[i][j]+=fit.variance[fit.geometry.names.indexOf("residual:"+d.group()[a])];
        }
        return new Matrix(v);
    }
    @Test void frozenGlSMatchesIndependentDenseReferenceAndNeverRefitsVariance(@TempDir Path cache)throws Exception {
        var d=QPooledPedigreeModelTest.data();var model=QPooledPedigreeModelTest.model(d);
        for(int[] mask:new int[][]{MASK,java.util.stream.IntStream.range(0,96).filter(i->i!=7&&i!=52).toArray()}) {
            var base=model.fixedNullGeometry(mask);assertSame(base,model.fixedNullGeometry(mask));
            Random random=new Random(7309);double[][] g=new double[3][mask.length];double[] y=new double[mask.length];
            for(int i=0;i<mask.length;i++){g[0][i]=random.nextInt(3);g[1][i]=random.nextInt(3);g[2][i]=g[0][i];y[i]=3*g[0][i]+2*g[1][i]+.3*d.y()[mask[i]];}
            String trait="synthetic-"+mask.length;var baseline=QPooledNullCache.fit(base,y,trait,cache,false);int fits=model.fitExecutions();
            var locus=QPooledConditionalRunner.memoryLocus(new String[]{"a","b","alias-a"},g,base);
            var selected=QPooledConditionalRunner.select(trait,base,y,locus,-3,20,null,cache,false,QPooledConditionalRunner.BackwardPass.FINAL,0,baseline);
            assertEquals(fits,model.fitExecutions(),"Selection must not estimate another covariance");
            assertEquals("complete",selected.status());assertEquals(List.of(0,1),selected.selected());assertTrue(selected.remainingLog10P()>-3);
            var v=covariance(baseline,d);var vi=inverseSPD(v);double[][] joint=QPooledConditionalRunner.jointEffects(base,y,locus,selected);
            var nuisance=orthogonalCovariates(d.x(),mask);
            Matrix full=new Matrix(mask.length,9);
            for(int i=0;i<mask.length;i++){for(int j=0;j<7;j++)full.set(i,j,nuisance.q[i][j]);full.set(i,7,g[0][i]);full.set(i,8,g[1][i]);}
            Matrix beta=inverseSPD(full.transpose().times(vi).times(full)).times(full.transpose()).times(vi).times(new Matrix(y,y.length));
            for(var hit:selected.finalTests()) {
                assertArrayEquals(baseline.variance,hit.fit().variance,0);assertArrayEquals(baseline.weights,hit.fit().weights,0);
                assertTrue(Double.isNaN(hit.fit().maximumScore));assertEquals(0,hit.fit().iterations);assertEquals(baseline.responseScale,hit.fit().responseScale,0);
                Matrix x=new Matrix(mask.length,8);
                for(int i=0;i<mask.length;i++){for(int j=0;j<7;j++)x.set(i,j,nuisance.q[i][j]);x.set(i,7,g[1-hit.row()][i]);}
                Matrix info=x.transpose().times(vi).times(x),p=vi.minus(vi.times(x).times(inverseSPD(info)).times(x.transpose()).times(vi));
                Matrix genotype=new Matrix(g[hit.row()],y.length),response=new Matrix(y,y.length);
                double u=genotype.transpose().times(p).times(response).get(0,0),information=genotype.transpose().times(p).times(genotype).get(0,0);
                assertEquals(u/information,hit.association().beta(),2e-9);assertEquals(1/Math.sqrt(information),hit.association().se(),2e-9);
                assertEquals(u*u/information,hit.association().statistic(),2e-8);
                double referenceLogP=jdistlib.ChiSquare.cumulative(u*u/information,1,false,true)/Math.log(10);
                assertEquals(referenceLogP,hit.association().log10P(),2e-8);
                double ll=-.5*((mask.length-8)*Math.log(2*Math.PI)+Math.log(v.det())+Math.log(info.det())+2*nuisance.logR+response.transpose().times(p).times(response).get(0,0));
                assertEquals(ll,hit.fit().logLik,2e-8);
                assertEquals(beta.get(7+hit.row(),0),joint[hit.row()][0],2e-9);
                assertEquals(hit.association().beta(),joint[hit.row()][0],2e-9);assertEquals(hit.association().se(),joint[hit.row()][1],2e-9);assertEquals(hit.association().log10P(),joint[hit.row()][2],2e-8);
                assertThrows(IllegalStateException.class,()->hit.fit().geometry.fit(y));
                assertThrows(IllegalStateException.class,()->hit.fit().geometry.nullCacheKey(trait,y));
            }
            var every=QPooledConditionalRunner.select(trait,base,y,locus,-3,20,null,cache,false,QPooledConditionalRunner.BackwardPass.EVERY_STEP,0,baseline);
            assertEquals(selected.selected(),every.selected());assertEquals(fits,model.fitExecutions());
            assertTrue(QPooledNullCache.fit(base,y,trait,cache,false).reused);
        }
        try(var files=Files.walk(cache)){assertEquals(2,files.filter(p->p.toString().endsWith(".qnull")).count(),"Only original nulls may be cached");}
    }
    @Test void originalNullGuardAndGeometryBindingArePreserved()throws Exception {
        var d=QPooledPedigreeModelTest.data();var model=QPooledPedigreeModelTest.model(d);var base=model.fixedNullGeometry(MASK);
        assertThrows(QPooledPedigreeModel.Unestimable.class,()->base.fit(Arrays.stream(d.x()).mapToDouble(x->x[3]).toArray()));
        var fit=base.fit(d.y());var conditioned=base.conditionedFixedCovariance(new double[][]{d.y()});
        var explained=conditioned.fitFixedCovariance(fit);double norm=0;for(double value:explained.py)norm+=value*value;
        assertTrue(norm<1e-20,"Explained conditional response must not be normalized into noise");
        assertArrayEquals(fit.variance,explained.variance,0);
        assertThrows(IllegalArgumentException.class,()->model.geometry(MASK).conditionedFixedCovariance(new double[][]{d.g()}).fitFixedCovariance(fit));
        assertThrows(IllegalArgumentException.class,()->conditioned.fitFixedCovariance(model.geometry(MASK).fit(d.y())));
        var invalid=new QPooledPedigreeModel.Fit(base,fit.variance,fit.weights,fit.py,fit.inverse,fit.responseScale,fit.logLik,2e-6,fit.iterations);
        assertThrows(IllegalArgumentException.class,()->conditioned.fitFixedCovariance(invalid));
    }
    @Test void fixedCisAndNestedTransMeanFitsKeepOriginalCovariance()throws Exception {
        var d=QPooledPedigreeModelTest.data();var model=QPooledPedigreeModelTest.model(d);var base=model.fixedNullGeometry(MASK);var fit=base.fit(d.y());int fits=model.fitExecutions();
        double[] cis=d.g(),trans=new double[96];for(int i=0;i<96;i++)trans[i]=Math.sin(i*.513);
        var fixed=base.conditionedOnCisFixedCovariance(new double[][]{cis,cis},true);assertEquals(base.p+1,fixed.p);
        var joint=fixed.conditionedFixedCovariance(new double[][]{trans}).fitFixedCovariance(fit);assertEquals(base.p+2,joint.geometry.p);
        assertArrayEquals(fit.variance,joint.variance,0);assertArrayEquals(fit.weights,joint.weights,0);assertEquals(fits,model.fitExecutions());
        var direct=base.conditionedFixedCovariance(new double[][]{cis,trans}).fitFixedCovariance(fit);
        assertEquals(direct.logLik,joint.logLik,2e-10);assertArrayEquals(direct.py,joint.py,2e-10);
    }
    @Test void optionAndCheckpointAreExplicitAndAuditDistinguishesGlS(@TempDir Path root)throws Exception {
        assertEquals("refit",new QeQTLAnalysisConfig(Map.of()).getConditionalCovariance());
        assertEquals("fixed-null",new QeQTLAnalysisConfig(Map.of("conditional_covariance","FIXED-NULL")).getConditionalCovariance());
        assertThrows(IllegalArgumentException.class,()->new QeQTLAnalysisConfig(Map.of("conditional_covariance","other")).getConditionalCovariance());
        assertThrows(IllegalArgumentException.class,()->QeQTLCommandLine.parse(new String[]{"--conditional-covariance","fixed-null"}));
        var config=QPooledConditionalPipelineTest.config(root);config.set("mixed_null_cache_dir",root.resolve("shared-nulls").toString());config.set("conditional_covariance","fixed-null");config.set("conditional_backward","final");config.set("conditional_p","0.001");
        QPooledConditionalPipelineTest.run(config);Path out=root.resolve("out.csv"),audit=Path.of(out+".conditional.tsv");byte[] rows=Files.readAllBytes(out),audits=Files.readAllBytes(audit);
        var csv=Files.readAllLines(out);assertTrue(csv.size()>1);assertTrue(csv.get(0).endsWith("CovarianceFitsExecuted"));
        for(String row:csv.subList(1,csv.size())){assertTrue(row.contains("conditional-fixed-null-pedigree-block-score"));assertTrue(row.contains(",0,NaN,"));assertTrue(row.contains(",fixed-null,7,"));}
        var lines=Files.readAllLines(audit);assertTrue(lines.get(0).contains("GLSFitsRequested"));assertFalse(lines.get(0).contains("NullFitsRequested"));
        for(String line:lines.subList(1,lines.size())){assertTrue(line.endsWith("\tfalse\t1\t1"));assertTrue(line.contains("\tcomplete\t"));}
        config.set("resume","true");QPooledConditionalPipelineTest.run(config);assertArrayEquals(rows,Files.readAllBytes(out));assertArrayEquals(audits,Files.readAllBytes(audit));
        config.set("conditional_covariance","refit");assertThrows(java.io.IOException.class,()->QPooledConditionalPipelineTest.run(config));assertArrayEquals(rows,Files.readAllBytes(out));
        config.set("conditional_covariance","fixed-null");config.set("resume","false");config.set("conditional_cache_mb","0");config.set("output_file",root.resolve("stream.csv").toString());QPooledConditionalPipelineTest.run(config);
        assertEquals(csv.subList(0,1),Files.readAllLines(root.resolve("stream.csv")).subList(0,1));
        // Only baseline cache reuse changes the appended provenance columns.
        for(int i=1;i<csv.size();i++)assertEquals(csv.get(i).replace(",false,1,1",",true,1,0"),Files.readAllLines(root.resolve("stream.csv")).get(i));
    }
    @Test void fixedCovarianceCudaMatchesScalar()throws Exception{checkBackend(new gov.nih.gpu.cuda.CudaGpuBackend());}
    @Test void optionalStateRecoveryNeverRefitsFixedCovariance()throws Exception {
        var d=QPooledPedigreeModelTest.data();var model=QPooledPedigreeModelTest.model(d);var base=model.fixedNullGeometry(MASK);
        Random random=new Random(7309);double[][] g=new double[2][96];double[] y=new double[96];
        for(int i=0;i<96;i++){g[0][i]=random.nextInt(3);g[1][i]=random.nextInt(3);y[i]=3*g[0][i]+2*g[1][i]+.3*d.y()[i];}
        var covariance=base.fit(y);int fits=model.fitExecutions();var locus=QPooledConditionalRunner.memoryLocus(new String[]{"a","b"},g,base);
        var primary=new QPooledConditionalRunner.Selection(List.of(0),List.of(),Map.of(0,-10.),Map.of(0,1),"selection-cycle",Double.NaN,0,0,"synthetic-forced-cycle",null);
        var result=QPooledConditionalRunner.searchCycleSelections("synthetic-fixed-state",base,y,locus,null,null,false,20,-3,primary,4,covariance);
        assertEquals("complete",result.status());assertEquals(List.of(0,1),result.selected());assertEquals(fits,model.fitExecutions());
        for(var hit:result.finalTests()){assertArrayEquals(covariance.variance,hit.fit().variance,0);assertTrue(Double.isNaN(hit.fit().maximumScore));}
    }
    @Test void fixedCovarianceOpenClMatchesScalar()throws Exception{checkBackend(new gov.nih.gpu.opencl.JoclGpuBackend());}
    @Test void fixedCovarianceCpuMatchesScalar()throws Exception{checkBackend(new gov.nih.gpu.cpu.CpuBackend());}
    private void checkBackend(GpuBackend backend)throws Exception {
        List<GpuDevice> devices;try{devices=new GpuRuntime(backend).getGpuDevices(true,true);}catch(RuntimeException|LinkageError e){Assumptions.abort("Runtime unavailable: "+e);return;}
        Assumptions.assumeFalse(devices.isEmpty(),"No eligible backend");var d=QPooledPedigreeModelTest.data();var base=QPooledPedigreeModelTest.model(d).fixedNullGeometry(MASK);var baseline=base.fit(d.y());
        try(var pool=new GpuContextPool(new GpuContext[]{devices.get(0).openContext()})) {
            QPooledScoreRunner.compile(pool);
            for(int terms:new int[]{1,9}) {
                double[][] condition=new double[terms][96];for(int j=0;j<terms;j++)for(int i=0;i<96;i++)condition[j][i]=Math.sin((i+1)*(j+1)*.613);
                var geometry=base.conditionedFixedCovariance(condition);var fit=geometry.fitFixedCovariance(baseline);double[][] g=new double[17][96];
                for(int j=0;j<17;j++)for(int i=0;i<96;i++)g[j][i]=Math.cos((i+1)*(j+1)*.317);
                g=geometry.rotateRows(g);var actual=QPooledScoreRunner.products(g,fit,pool);
                for(int j=0;j<17;j++){assertArrayEquals(fit.products(g[j]),actual[j],2e-9);assertEquals(fit.score(g[j],fit.products(g[j])).log10P(),fit.score(g[j],actual[j]).log10P(),2e-8);}
            }
            System.out.println("FIXED_COVARIANCE_FP64_PASS "+backend.getName()+" "+devices.get(0).getName()+" driver="+devices.get(0).getDriverVersion());
        }
    }
}
