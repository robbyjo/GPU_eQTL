/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import gov.nih.eqtl.settest.QSetMatrixOperations;
import gov.nih.gpu.SpectralLinearAlgebra;
import java.util.*;

/** One fitted conditioning model per trait, MAF ceiling and selection round. */
final class QConditionalSkatNull {
    record Window(String id, double[][] dosages, double[] weights) {
        Window {
            if (id==null || dosages.length==0 || dosages.length!=weights.length)
                throw new IllegalArgumentException("Invalid conditioning window");
            for (double w:weights) if (!(w>0) || !Double.isFinite(w))
                throw new IllegalArgumentException("Invalid conditioning weight in "+id);
        }
    }
    private record Pattern(double[] row) {
        @Override public boolean equals(Object o) { return o instanceof Pattern p && Arrays.equals(row,p.row); }
        @Override public int hashCode() { return Arrays.hashCode(row); }
    }

    private final QPooledPedigreeModel.Fit fixed;
    private final QConditionalSkatKernel kernel;
    private final int addedRank;
    private final double[] response;
    private final double[][] fixedProjection;
    private final QConditionalSkatKernelSpace space;

    private QConditionalSkatNull(QPooledPedigreeModel.Fit fixed, QConditionalSkatKernel kernel, int rank, boolean checkKernel) {
        this.fixed=fixed;
        this.kernel=kernel;
        this.addedRank=rank;
        this.response=kernel==null?fixed.skatResponse():kernel.response;
        this.fixedProjection=kernel==null?fixed.skatBasis():null;
        if (kernel!=null) this.space=kernel.space;
        else if (checkKernel) this.space=new QConditionalSkatKernelSpace(fixed.geometry,new double[0][],new int[0],fixed.variance.length);
        else this.space=null;
    }

    static QConditionalSkatNull fit(String mode, QPooledPedigreeModel.Fit baseline, double[] y, List<Window> selected) {
        if (selected.isEmpty()) return new QConditionalSkatNull(baseline,null,0,mode.equals("kernel"));
        if (mode.equals("kernel")) return new QConditionalSkatNull(baseline,new QConditionalSkatKernel(baseline,y,selected),0,true);
        var geometry=baseline.geometry;
        List<double[]> rows=new ArrayList<>();
        boolean burdenMode=mode.equals("burden");
        double[] burdenTolerance=burdenMode?new double[selected.size()]:null;
        long originalColumns=selected.size();
        if (burdenMode) {
            for (Window window:selected) {
                double[] burden=new double[geometry.n];
                double weightScale=Arrays.stream(window.weights).max().orElseThrow();
                double inputNorm=0;
                for (int j=0;j<window.dosages.length;j++) {
                    double[] row=window.dosages[j];
                    if (row.length!=geometry.n) throw new IllegalArgumentException("Invalid conditioning dosage length");
                    double weight=window.weights[j]/weightScale;
                    double sumSquares=0;
                    for (int i=0;i<row.length;i++) {
                        burden[i]=Math.fma(weight,row[i],burden[i]);
                        sumSquares+=row[i]*row[i];
                    }
                    inputNorm+=weight*Math.sqrt(sumSquares);
                }
                // Opposite effect alleles can cancel to within centering and summation error.
                // Measure this against the terms of this burden before normalizing its residual.
                burdenTolerance[rows.size()]=Math.ulp(1.0)*(window.dosages.length+1.0)*inputNorm;
                rows.add(burden);
            }
        } else if (mode.equals("svd")) {
            // Exact repeated dosage columns contribute sqrt(multiplicity) copies of their direction to the SVD.
            originalColumns=selected.stream().mapToLong(w -> w.dosages.length).sum();
            Map<Pattern,Double> patterns=new LinkedHashMap<>();
            for (Window window:selected) for (double[] row:window.dosages) patterns.merge(new Pattern(row),1.0,Math::hypot);
            rows.addAll(scaledRows(patterns));
        } else throw new IllegalArgumentException("Unknown SKAT conditioning mode: "+mode);
        int n=geometry.n,m=rows.size();
        guard((double)n*m);
        double[][] rotated=geometry.rotateRows(rows.toArray(double[][]::new));
        double[] matrix=new double[Math.multiplyExact(n,m)];
        for (int j=0;j<m;j++) {
            double[] column=rotated[j];
            project(geometry,column);
            // A burden is one fixed covariate. Its units must not determine the rank of another window.
            if (burdenMode) {
                double norm=0;
                for (double value:column) norm=Math.hypot(norm,value);
                if (norm<=burdenTolerance[j]) Arrays.fill(column,0);
                else for (int i=0;i<n;i++) column[i]/=norm;
            }
            for (int i=0;i<n;i++) matrix[i*m+j]=column[i];
        }
        try (var algebra=SpectralLinearAlgebra.open()) {
            var svd=algebra.thinSvd(matrix,n,m);
            // Exact repeated columns change matrix width even when their singular spectrum is compressed.
            double tolerance=Math.ulp(1.0)*Math.max(n,originalColumns)*svd.values()[0];
            int rank=0;
            for (double value:svd.values()) {
                if (!Double.isFinite(value)) throw new ArithmeticException("Nonfinite conditioning singular value");
                if (value>tolerance) rank++;
            }
            if (rank==0) return new QConditionalSkatNull(baseline,null,0,false);
            if (geometry.p+rank+1>=n) throw new QPooledPedigreeModel.Unestimable("Conditioning exhausts residual degrees of freedom");
            double[][] basis=new double[rank][];
            for (int j=0;j<rank;j++) {
                double[] pc=new double[n];
                for (int i=0;i<n;i++) pc[i]=svd.left()[i*svd.values().length+j];
                basis[j]=geometry.unrotate(pc);
            }
            var fit=geometry.conditioned(basis).fit(y);
            return new QConditionalSkatNull(fit,null,rank,false);
        }
    }

    static List<double[]> weightedPatterns(Window window) {
        Map<Pattern,Double> patterns=new LinkedHashMap<>();
        for (int j=0;j<window.dosages.length;j++)
            patterns.merge(new Pattern(window.dosages[j]),window.weights[j],Math::hypot);
        return scaledRows(patterns);
    }
    private static List<double[]> scaledRows(Map<Pattern,Double> patterns) {
        if (!patterns.isEmpty()) guard((double)patterns.size()*patterns.keySet().iterator().next().row.length);
        List<double[]> result=new ArrayList<>(patterns.size());
        for (var entry:patterns.entrySet()) {
            double w=entry.getValue();double[] row=entry.getKey().row;
            if (w!=1) {
                row=row.clone();
                for (int i=0;i<row.length;i++) row[i]*=w;
            }
            result.add(row);
        }
        return result;
    }

    /** All rows and Q are in the orthogonal pedigree eigencoordinates for the observed trait mask. */
    static void project(QPooledPedigreeModel.Geometry g,double[] row) {
        double original=Math.sqrt(dot(row,row));
        if (!Double.isFinite(original)) throw new ArithmeticException("Nonfinite conditioning dosage norm");
        for (int pass=0;pass<2;pass++) {
            double[] coeff=new double[g.p];
            for (int i=0;i<g.n;i++) for (int j=0;j<g.p;j++) coeff[j]+=g.q[i][j]*row[i];
            for (int i=0;i<g.n;i++) for (int j=0;j<g.p;j++) row[i]-=g.q[i][j]*coeff[j];
        }
        if (Math.sqrt(dot(row,row))<=Math.ulp(1.0)*(g.n+g.p)*original) Arrays.fill(row,0);
    }
    static double dot(double[] a,double[] b) {
        double value=0;
        for (int i=0;i<a.length;i++) value+=a[i]*b[i];
        return value;
    }
    /** Leave room for the tile, input rows and native workspace in addition to resident Java QR/SVD arrays. */
    static void guard(double elements) {
        if (elements>Integer.MAX_VALUE-8 || elements*8*12>Runtime.getRuntime().maxMemory()*.4)
            throw new IllegalArgumentException("Conditional SKAT factorization exceeds workspace budget; increase -Xmx or reduce the conditioning panel");
    }
    double[][] residuals(double[][] rows,QSetMatrixOperations ops) {
        return kernel==null?fixed.skatResiduals(rows,ops,fixedProjection):kernel.residuals(rows,ops);
    }
    QConditionalSkatKernelSpace.Tile kernelContrasts(double[][] centered) {
        return space==null?null:space.tile(centered);
    }
    double[] response() { return response; }
    double responseScale() { return kernel==null?fixed.responseScale:kernel.scale; }
    int rank() { return addedRank; }
    String variances() { return kernel==null?fixed.variances():kernel.variances; }
    double logLik() { return kernel==null?fixed.logLik:kernel.logLik; }
    double maximumScore() { return kernel==null?fixed.maximumScore:kernel.maximumScore; }
}
