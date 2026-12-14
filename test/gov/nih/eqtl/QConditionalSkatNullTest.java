/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.*;
import gov.nih.eqtl.settest.QSetMatrixOperations;
import java.util.*;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;

class QConditionalSkatNullTest {
    private static double dot(double[] x, double[] y) {
        double s=0;
        for (int i=0;i<x.length;i++) s+=x[i]*y[i];
        return s;
    }
    private static double[] centered(double[] x) {
        double mean=Arrays.stream(x).average().orElseThrow();
        return Arrays.stream(x).map(v->v-mean).toArray();
    }
    private static QPooledPedigreeModel.Geometry unrelated(int n) throws Exception {
        var d=QPooledPedigreeModelTest.data();
        double[][] x=new double[d.ids().length][1];
        String[] group=new String[x.length];
        for (int i=0;i<x.length;i++) {x[i][0]=1;group[i]=i==0?"FHS":"U";}
        return QPooledPedigreeModelTest.model(new QPooledPedigreeModelTest.Data(
            x,d.y(),d.g(),group,d.ids())).geometry(IntStream.rangeClosed(1,n).toArray());
    }
    @Test void singletonAliasesAndWeightedBurdenMatchExplicitFixedDesign() throws Exception {
        var d=QPooledPedigreeModelTest.data();int n=d.y().length;
        var geo=QPooledPedigreeModelTest.model(d).geometry(IntStream.range(0,n).toArray());
        double[] a=new double[n],b=new double[n];a[4]=1;b[17]=b[26]=1;
        double[][] rows={centered(a),centered(a),centered(b)};
        var w=new QConditionalSkatNull.Window("B",rows,new double[]{1,2,3});
        var base=geo.fit(d.y());double[] burden=new double[n];
        for(int i=0;i<n;i++)burden[i]=3*rows[0][i]+3*rows[2][i];
        try(var ops=new QSetMatrixOperations(null)) {
            for(String mode:List.of("svd","burden")) {
                boolean svd=mode.equals("svd");
                var f=QConditionalSkatNull.fit(mode,base,d.y(),List.of(w));
                var reference=geo.conditioned(svd?new double[][]{rows[0],rows[2]}:new double[][]{burden}).fit(d.y());
                assertEquals(svd?2:1,f.rank());
                double[][] target={centered(d.g()),burden};
                double[][] actual=f.residuals(target,ops),expected=reference.skatResiduals(target,ops);
                assertEquals(dot(expected[0],reference.skatResponse())/reference.responseScale,
                    dot(actual[0],f.response())/f.responseScale(),1e-6);
                assertEquals(dot(expected[0],expected[0])/Math.pow(reference.responseScale,2),
                    dot(actual[0],actual[0])/Math.pow(f.responseScale(),2),1e-5);
                assertEquals(0,dot(actual[1],actual[1]),0);
            }
        }
    }

    @Test void twoConditioningKernelsAndPedigreeMatchDenseGLSAndRestrictedLikelihood() throws Exception {
        var d=QPooledPedigreeModelTest.data();int n=d.y().length;
        var geo=QPooledPedigreeModelTest.model(d).geometry(IntStream.range(0,n).toArray());
        double[] a=new double[n],b=new double[n],target=centered(d.g()),y=d.y().clone();
        a[0]=a[12]=a[71]=1;b[7]=b[14]=b[61]=1;
        a=centered(a);b=centered(b);
        for(int i=0;i<n;i++)y[i]+=3*a[i]-4*b[i];
        List<QConditionalSkatNull.Window> windows=List.of(
            new QConditionalSkatNull.Window("A",new double[][]{a},new double[]{.8}),
            new QConditionalSkatNull.Window("B",new double[][]{b},new double[]{1.4}));
        var f=QConditionalSkatNull.fit("kernel",geo.fit(y),y,windows);
        double[] v=Arrays.stream(f.variances().split(";")).mapToDouble(s->Double.parseDouble(s.substring(s.lastIndexOf('=')+1))).toArray();
        assertEquals(geo.names.size()+2,v.length);
        var x=new gov.nih.jama.Matrix(geo.q);
        var yy=new gov.nih.jama.Matrix(geo.rotate(y),n);
        var g=new gov.nih.jama.Matrix(geo.rotate(target),n);
        double[] ar=geo.rotate(a),br=geo.rotate(b);
        double[][] dense=new double[n][n];
        for (int i=0;i<n;i++) for (int j=0;j<n;j++) {
            dense[i][j]=v[v.length-2]*.64*ar[i]*ar[j]+v[v.length-1]*1.96*br[i]*br[j];
            if(i==j)dense[i][j]+=v[0]*geo.eigen[i]+v[geo.residual[i]];
        }
        var covariance=new gov.nih.jama.Matrix(dense);
        var inverse=positiveInverse(covariance);
        var ix=inverse.times(x);var information=x.transpose().times(ix);
        var projection=inverse.minus(ix.times(positiveInverse(information)).times(ix.transpose()));
        double likelihood=-.5*((n-geo.p)*Math.log(2*Math.PI)+logDet(covariance)+logDet(information)
            +2*geo.logR+yy.transpose().times(projection).times(yy).get(0,0));
        assertEquals(likelihood,f.logLik(),1e-6);
        // Independently evaluate all REML scores from the dense P matrix.
        double[] py=projection.times(yy).getColumnPackedCopy(),score=new double[v.length];
        for (int i=0;i<n;i++) {
            double diff=projection.get(i,i)-py[i]*py[i];
            score[0]+=geo.eigen[i]*diff;score[geo.residual[i]]+=diff;
        }
        for (int j=0;j<2;j++) {
            var col=new gov.nih.jama.Matrix(j==0?ar:br,n);
            double coefficient=col.transpose().times(projection).times(yy).get(0,0);
            score[v.length-2+j]=(j==0?.64:1.96)*(col.transpose().times(projection).times(col).get(0,0)-coefficient*coefficient);
        }
        for (int j=0;j<v.length;j++) {
            double gradient=.5*v[j]*score[j],unit=v[j]/Math.pow(f.responseScale(),2);
            if (unit<=1.000001e-10) gradient=Math.min(gradient,0);
            if (unit>=.999999e10) gradient=Math.max(gradient,0);
            assertEquals(0,gradient,1.5e-6,"dense projected REML gradient "+j);
        }
        try(var operations=new QSetMatrixOperations(null)) {
            var projected=f.residuals(new double[][]{target},operations)[0];
            assertEquals(g.transpose().times(projection).times(yy).get(0,0),
                dot(projected,f.response())/f.responseScale(),1e-6);
            assertEquals(g.transpose().times(projection).times(g).get(0,0),
                dot(projected,projected)/Math.pow(f.responseScale(),2),1e-6);
        }
    }
    private static gov.nih.jama.Matrix positiveInverse(gov.nih.jama.Matrix m) {
        int n=m.getRowDimension();
        var sym=m.plus(m.transpose()).times(.5);
        var identity=gov.nih.jama.Matrix.identity(n,n);
        var l=sym.chol().getL().getArray();
        double[][] result=identity.getArrayCopy();
        for(int column=0;column<n;column++) {
            for(int i=0;i<n;i++) {
                for(int j=0;j<i;j++)result[i][column]-=l[i][j]*result[j][column];
                result[i][column]/=l[i][i];
            }
            for(int i=n-1;i>=0;i--) {
                for(int j=i+1;j<n;j++)result[i][column]-=l[j][i]*result[j][column];
                result[i][column]/=l[i][i];
            }
        }
        var inverse=new gov.nih.jama.Matrix(result);
        assertTrue(sym.times(inverse).minus(identity).normInf()<1e-9);
        return inverse;
    }
    private static double logDet(gov.nih.jama.Matrix m) {
        var l=m.chol().getL();double value=0;
        for(int i=0;i<m.getRowDimension();i++)value+=2*Math.log(l.get(i,i));
        return value;
    }

    @Test void cudaConditionalProducts() throws Exception { compareBackend(new gov.nih.gpu.cuda.CudaGpuBackend()); }
    @Test void openClConditionalProducts() throws Exception { compareBackend(new gov.nih.gpu.opencl.JoclGpuBackend()); }
    @Test void cpuConditionalProducts() throws Exception { compareBackend(new gov.nih.gpu.cpu.CpuBackend()); }

    private void compareBackend(gov.nih.gpu.GpuBackend backend) throws Exception {
        List<gov.nih.gpu.GpuDevice> devices;
        try {devices=new gov.nih.gpu.GpuRuntime(backend).getGpuDevices(true,true);}
        catch (RuntimeException|LinkageError e) {org.junit.jupiter.api.Assumptions.abort("Unavailable: "+e);return;}
        org.junit.jupiter.api.Assumptions.assumeFalse(devices.isEmpty(),"No eligible "+backend.getName());
        int n=24;
        double[] a=new double[n],b=new double[n],y=new double[n],g=new double[n];
        a[2]=a[5]=1;b[7]=b[22]=1;
        a=centered(a);b=centered(b);
        for(int i=0;i<n;i++) {y[i]=2*a[i]-3*b[i]+Math.sin(i);g[i]=i%7==0?1:0;}
        g=centered(g);
        var base=unrelated(n).fit(y);
        List<QConditionalSkatNull.Window> windows=List.of(new QConditionalSkatNull.Window("w",new double[][]{a,b},new double[]{1,2}));
        try(var ctx=devices.get(0).openContext();var ops=new QSetMatrixOperations(new gov.nih.gpu.GpuContext[]{ctx});
            var scalar=new QSetMatrixOperations(null)) {
            double[][] target={g,b};
            for(String mode:List.of("svd","burden","kernel")) {
                var fit=QConditionalSkatNull.fit(mode,base,y,windows);
                var exact=fit.residuals(target,scalar);
                var accelerated=fit.residuals(target,ops);
                var score=ops.cross(accelerated,new double[][]{fit.response()},"test-score");
                var covariance=ops.cross(accelerated,accelerated,"test-covariance");
                for(int j=0;j<target.length;j++) {
                    assertEquals(dot(exact[j],fit.response()),score[j][0],1e-9);
                    for(int h=0;h<target.length;h++)assertEquals(dot(exact[j],exact[h]),covariance[j][h],1e-9);
                }
            }
        }
    }

    @Test void directThinSvdRetainsSmallEstimableDirectionsOnWideAndTallMatrices() {
        String previous=System.getProperty("eqtl.cpu.blas");
        try {
            for(String engine:List.of("java","auto")) {
                System.setProperty("eqtl.cpu.blas",engine);
                for(int[] shape:List.of(new int[]{20,3},new int[]{3,20})) {
                    int n=shape[0],m=shape[1];
                    double[] matrix=new double[n*m];
                    matrix[0]=matrix[1]=1;matrix[m+1]=1e-10;
                    try(var algebra=gov.nih.gpu.SpectralLinearAlgebra.open()) {
                        var svd=algebra.thinSvd(matrix,n,m);
                        assertEquals(Math.sqrt(2),svd.values()[0],1e-14);
                        assertEquals(1e-10/Math.sqrt(2),svd.values()[1],1e-22);
                        for(int a=0;a<2;a++) for(int b=0;b<2;b++) {
                            double prod=0;
                            for(int i=0;i<n;i++) prod+=svd.left()[3*i+a]*svd.left()[3*i+b];
                            assertEquals(a==b?1:0,prod,1e-12);
                        }
                    }
                }
            }
        } finally {if(previous==null)System.clearProperty("eqtl.cpu.blas");else System.setProperty("eqtl.cpu.blas",previous);}
    }

    @Test void fittedWindowKernelMatchesClosedFormRestrictedLikelihoodAndDenseScore() throws Exception {
        int n=24;var geo=unrelated(n);double[] g=new double[n],e=new double[n],h=new double[n];
        g[0]=g[1]=1;g=centered(g);
        for(int i=0;i<n;i++){e[i]=i%2==0?1:-1;h[i]=i%4==0?1:0;}
        h=centered(h);double[] y=new double[n];
        for(int i=0;i<n;i++)y[i]=5*g[i]+e[i];
        var w=new QConditionalSkatNull.Window("B",new double[][]{g,g},new double[]{.6,.8});
        var base=geo.fit(y);
        double gg=dot(g,g),s2=dot(e,e)/(n-2),tau=(25*gg-s2)/gg;
        try(var ops=new QSetMatrixOperations(null)) {
            var f=QConditionalSkatNull.fit("kernel",base,y,List.of(w));
            double u=dot(h,y)/s2-tau*dot(h,g)*dot(g,y)/(s2*(s2+tau*gg));
            double c=dot(h,h)/s2-tau*dot(h,g)*dot(g,h)/(s2*(s2+tau*gg));
            double[] r=f.residuals(new double[][]{h},ops)[0];
            assertEquals(u,dot(r,f.response())/f.responseScale(),2e-5);
            assertEquals(c,dot(r,r)/Math.pow(f.responseScale(),2),2e-5);
            assertEquals(0,f.rank());
            var tile=f.kernelContrasts(new double[][]{g,h});
            assertFalse(tile.distinguishable(new int[]{0},new double[]{2}),"same carriers under a new ID");
            assertTrue(tile.distinguishable(new int[]{0,1},new double[]{2,1}),"additional contrast remains");
            assertTrue(f.maximumScore()<=QPooledPedigreeModel.SCORE_TOLERANCE);
            assertThrows(QPooledPedigreeModel.Unestimable.class,()->QConditionalSkatNull.fit("kernel",base,y,List.of(w,
                new QConditionalSkatNull.Window("alias",w.dosages(),w.weights()))));
        }
    }
}
