/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import gov.nih.eqtl.settest.QSetMatrixOperations;
import gov.nih.gpu.SpectralLinearAlgebra;
import java.util.*;
import static gov.nih.eqtl.QConditionalSkatNull.dot;

/** Exact penalized thin QR for V = D + sum_j tau_j Z_j Z_j' in rotated pedigree coordinates. */
final class QConditionalSkatKernel {
    private final QPooledPedigreeModel.Geometry geometry;
    private final int n, p, r, k, components;
    private final double[][] z;
    private final int[] owner;
    private final double[] lower,upper;
    final QConditionalSkatKernelSpace space;
    private final double[][] basis;
    private final double[] sqrtWeights;
    final double[] response;
    final double scale,logLik,maximumScore;
    final String variances;

    QConditionalSkatKernel(QPooledPedigreeModel.Fit baseline,double[] y,List<QConditionalSkatNull.Window> windows) {
        geometry=baseline.geometry;n=geometry.n;p=geometry.p;
        int diagonal=geometry.names.size();
        components=diagonal+windows.size();
        lower=Arrays.copyOf(geometry.lowerBounds,components);
        upper=Arrays.copyOf(geometry.upperBounds,components);
        Arrays.fill(lower,diagonal,components,Math.log(1e-10));
        Arrays.fill(upper,diagonal,components,Math.log(1e10));
        List<double[]> columns=new ArrayList<>();
        List<Integer> group=new ArrayList<>();
        for (int j=0;j<windows.size();j++) {
            var rows=QConditionalSkatNull.weightedPatterns(windows.get(j));
            for (double[] row:rows) {columns.add(row);group.add(diagonal+j);}
        }
        r=columns.size();k=Math.addExact(p,r);
        QConditionalSkatNull.guard((double)(n+(long)r)*k);
        z=geometry.rotateRows(columns.toArray(double[][]::new));
        owner=group.stream().mapToInt(Integer::intValue).toArray();
        for (double[] col:z) QConditionalSkatNull.project(geometry,col);
        space=new QConditionalSkatKernelSpace(geometry,z,owner,components);

        // Subtract an equivalent fixed-effect offset before scaling tiny continuous traits.
        double[] yy=y.clone();double magnitude=0,expansion=1;
        if (geometry.hasIntercept) {
            for (int i=0;i<n;i++) yy[i]-=y[0];
            if (Arrays.stream(yy).anyMatch(v->!Double.isFinite(v))) {
                expansion=2;
                for (int i=0;i<n;i++) yy[i]=y[i]/2-y[0]/2;
            }
        }
        for (double v:yy) magnitude=Math.max(magnitude,Math.abs(v));
        if (!(magnitude>0) || !Double.isFinite(magnitude)) throw new QPooledPedigreeModel.Unestimable("Invalid residual phenotype scale");
        for (int i=0;i<n;i++) yy[i]/=magnitude;
        yy=geometry.rotate(yy);QConditionalSkatNull.project(geometry,yy);
        double sd=Math.sqrt(dot(yy,yy)/(n-p));scale=magnitude*sd*expansion;
        if (!(scale>0) || !Double.isFinite(scale)) throw new QPooledPedigreeModel.Unestimable("Invalid residual phenotype scale");
        for (int i=0;i<n;i++) yy[i]/=sd;
        State best;
        try (var algebra=SpectralLinearAlgebra.open()) { best=optimize(yy,algebra); }
        maximumScore=best.maximum;
        logLik=-best.objective-(n-p)*Math.log(scale);
        sqrtWeights=best.sqrtWeights;
        response=best.projection.residual();
        basis=new double[n+r][k];
        for (int i=0;i<n+r;i++) System.arraycopy(best.projection.orthonormalColumns(),i*k,basis[i],0,k);
        StringJoiner report=new StringJoiner(";");
        for (int j=0;j<components;j++) {
            double v=best.variance[j]*scale*scale;
            if (!Double.isFinite(v) || (active(j) && !(v>0)))
                throw new ArithmeticException("Fitted conditioning covariance exceeds FP64 range");
            String name=j<diagonal?geometry.names.get(j):"kernel:"+windows.get(j-diagonal).id();
            report.add(name+"="+v);
        }
        variances=report.toString();
    }
    private boolean active(int j) { return j!=0 || !geometry.combinedIdentity; }

    private record State(double objective,double[] gradient,double maximum,double[] variance,
                         double[] sqrtWeights,SpectralLinearAlgebra.QrProjection projection) {}

    private State evaluate(double[] theta,double[] y,SpectralLinearAlgebra algebra) {
        double[] v=new double[components],gradient=new double[components],root=new double[n];
        for (int j=0;j<components;j++) v[j]=active(j)?Math.exp(theta[j]):0;
        double[] a=new double[Math.multiplyExact(n+r,k)],b=new double[n+r];
        double logdet=0;
        for (int i=0;i<n;i++) {
            double d=v[0]*geometry.eigen[i]+v[geometry.residual[i]];
            root[i]=1/Math.sqrt(d); logdet+=Math.log(d);
            for (int j=0;j<p;j++) a[i*k+j]=geometry.q[i][j]*root[i];
            b[i]=y[i]*root[i];
        }
        for (int j=0;j<r;j++) {
            double factor=Math.sqrt(v[owner[j]]);
            for (int i=0;i<n;i++) a[i*k+p+j]=z[j][i]*factor*root[i];
            a[(n+j)*k+p+j]=1;
        }
        // log |D| + 2 log |R| equals log |V| + log |Q' V^-1 Q|.
        // The lower identity block is the Gaussian prior on standardized random coefficients.
        var qr=algebra.projectResidual(a,b,n+r,k);
        for (int j=0;j<k;j++) logdet+=2*Math.log(Math.abs(qr.upper()[j*k+j]));
        double[] e=qr.residual(),q=qr.orthonormalColumns();
        double objective=.5*((n-p)*Math.log(2*Math.PI)+logdet+2*geometry.logR+dot(e,e));
        for (int i=0;i<n+r;i++) {
            double leverage=0;
            for (int j=0;j<k;j++) leverage+=q[i*k+j]*q[i*k+j];
            double term=.5*(1-leverage-e[i]*e[i]);
            if (i<n) {
                term*=root[i]*root[i];
                gradient[0]+=term*v[0]*geometry.eigen[i];
                gradient[geometry.residual[i]]+=term*v[geometry.residual[i]];
            } else gradient[owner[i-n]]+=term;
        }
        double maximum=0;
        for (int j=0;j<components;j++) maximum=Math.max(maximum,Math.abs(projected(j,gradient[j],theta[j])));
        if (!Double.isFinite(objective) || !Double.isFinite(maximum)) throw new ArithmeticException("Nonfinite conditional kernel REML objective");
        return new State(objective,gradient,maximum,v,root,qr);
    }

    private double projected(int j,double gradient,double theta) {
        if (!active(j) || (theta<=lower[j]+1e-9 && gradient>0) || (theta>=upper[j]-1e-9 && gradient<0)) return 0;
        return gradient;
    }
    private double[][] initialInverse() {
        double[][] h=new double[components][components];
        for (int j=0;j<components;j++) {
            int count=0;
            if (j<geometry.names.size()) {
                for(int i=0;i<n;i++) if (j==0?geometry.eigen[i]>0:geometry.residual[i]==j) count++;
            } else for (int col:owner) if(col==j) count++;
            h[j][j]=2.0/Math.max(1,count);
        }
        return h;
    }
    /** Bounded BFGS with analytic log-variance scores and a convergence test on free coordinates. */
    private State optimize(double[] y,SpectralLinearAlgebra algebra) {
        int used=0,limit=geometry.iterationLimit();
        double bestScore=Double.POSITIVE_INFINITY;
        for (int start=0;start<2;start++) {
            double[] theta=new double[components];
            Arrays.fill(theta,Math.log(.7));theta[0]=active(0)?Math.log(start==0?.2:.7):lower[0];
            for(int j=geometry.names.size();j<components;j++) theta[j]=Math.log(start==0?1:.05);
            double[][] h=initialInverse();
            State s=evaluate(theta,y,algebra);
            int stop=start==0?Math.max(1,limit/2):limit;
            while (used<stop && s.maximum>QPooledPedigreeModel.SCORE_TOLERANCE) {
                used++;
                double[] g=new double[components],direction=new double[components];
                for (int j=0;j<components;j++) g[j]=projected(j,s.gradient[j],theta[j]);
                double maximum=0;
                for (int j=0;j<components;j++) {
                    direction[j]=-dot(h[j],g);
                    if (!active(j) || (theta[j]<=lower[j] && direction[j]<0) || (theta[j]>=upper[j] && direction[j]>0)) direction[j]=0;
                    maximum=Math.max(maximum,Math.abs(direction[j]));
                }
                if (!(dot(s.gradient,direction)<0)) {
                    h=initialInverse();maximum=0;
                    for(int j=0;j<components;j++) { direction[j]=-h[j][j]*g[j]; maximum=Math.max(maximum,Math.abs(direction[j])); }
                }
                if (maximum>4) for (int j=0;j<components;j++) direction[j]*=4/maximum;
                State next=null;double[] trial=new double[components],step=new double[components];
                for (int line=0;line<45;line++) {
                    double alpha=Math.scalb(1.,-line);
                    for (int j=0;j<components;j++) {
                        trial[j]=Math.max(lower[j],Math.min(upper[j],theta[j]+alpha*direction[j]));
                        step[j]=trial[j]-theta[j];
                    }
                    if (Arrays.equals(trial,theta)) break;
                    double descent=dot(s.gradient,step);
                    if (descent>=0) continue;
                    var probe=evaluate(trial,y,algebra);
                    if (probe.objective<=s.objective+1e-4*descent ||
                        (probe.objective<=s.objective+16*Math.ulp(s.objective) && probe.maximum<s.maximum)) {
                        next=probe;break;
                    }
                }
                if (next==null) break;
                double[] change=new double[components],hc=new double[components];
                boolean changedBounds=false;
                for (int j=0;j<components;j++) {
                    double value=projected(j,next.gradient[j],trial[j]);
                    change[j]=value-g[j];changedBounds|=(value!=next.gradient[j])!=(g[j]!=s.gradient[j]);
                }
                double curvature=dot(step,change);
                if (!changedBounds && curvature>1e-14*dot(step,step)) {
                    for (int j=0;j<components;j++) hc[j]=dot(h[j],change);
                    double multiplier=(curvature+dot(change,hc))/(curvature*curvature);
                    for (int j=0;j<components;j++) for (int m=0;m<components;m++)
                        h[j][m]+=multiplier*step[j]*step[m]-(hc[j]*step[m]+step[j]*hc[m])/curvature;
                } else h=initialInverse();
                s=next;theta=trial;
            }
            if (s.maximum<=QPooledPedigreeModel.SCORE_TOLERANCE) return s;
            bestScore=Math.min(bestScore,s.maximum);
        }
        throw new ArithmeticException("Conditional kernel REML did not converge: projected log-variance score="+bestScore);
    }

    double[][] residuals(double[][] rows,QSetMatrixOperations ops) {
        double[][] rotated=geometry.rotateRows(rows),augmented=new double[rows.length][n+r];
        for (int j=0;j<rows.length;j++) for (int i=0;i<n;i++) augmented[j][i]=rotated[j][i]*sqrtWeights[i];
        return ops.residualize(augmented,basis);
    }
}
