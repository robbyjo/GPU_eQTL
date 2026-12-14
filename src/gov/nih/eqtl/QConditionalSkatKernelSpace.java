/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import gov.nih.gpu.SpectralLinearAlgebra;
import static gov.nih.eqtl.QConditionalSkatNull.dot;

/** Identifiability of variance components on the trait's error contrasts.
 * A candidate kernel adds information only if its projected covariance is linearly independent
 * of the projected fitted components. Products of thin factors avoid any sample-square matrices. */
final class QConditionalSkatKernelSpace {
    private static final double RELATIVE_GRAM_TOLERANCE=1e-10;
    private final QPooledPedigreeModel.Geometry geometry;
    private final int first,count;
    private final double[] norm;
    private final QPooledPedigreeModel.SmallCholesky factor;
    private final double[] columns;
    private final int[] owner;

    QConditionalSkatKernelSpace(QPooledPedigreeModel.Geometry geometry,double[][] z,int[] owner,int count) {
        this.geometry=geometry;this.owner=owner;this.count=count;
        first=geometry.combinedIdentity?1:0;
        columns=flat(z,geometry.n);
        double[][] gram=new double[count][count],base=geometry.projectedDiagonalGram();
        for (int i=0;i<base.length;i++) System.arraycopy(base[i],0,gram[i],0,base.length);
        if (z.length>0) {
            double[][] products=features(z,columns);
            for (int i=0;i<z.length;i++) for (int j=0;j<count;j++) gram[owner[i]][j]+=products[i][j];
            for (int i=base.length;i<count;i++)for (int j=0;j<base.length;j++)gram[j][i]=gram[i][j];
        }
        norm=new double[count-first];
        double[][] normalized=new double[norm.length][norm.length];
        for (int i=first;i<count;i++) {
            norm[i-first]=Math.sqrt(gram[i][i]);
            if (!(norm[i-first]>0) || !Double.isFinite(norm[i-first]))
                throw new QPooledPedigreeModel.Unestimable("Conditioning kernel lacks estimable residual contrasts");
            for (int j=first;j<=i;j++) normalized[i-first][j-first]=gram[i][j]/norm[i-first]/norm[j-first];
        }
        try {
            factor=new QPooledPedigreeModel.SmallCholesky(normalized);
            for (int i=0;i<norm.length;i++) if (factor.l[i][i]*factor.l[i][i]<=RELATIVE_GRAM_TOLERANCE)
                throw new ArithmeticException("Dependent covariance components");
        } catch (ArithmeticException e) {
            throw new QPooledPedigreeModel.Unestimable("Conditioning kernel is indistinguishable from another fitted covariance component");
        }
    }
    private static double[] flat(double[][] rows,int n) {
        double[] result=new double[Math.multiplyExact(rows.length,n)];
        for(int i=0;i<rows.length;i++) System.arraycopy(rows[i],0,result,i*n,n);
        return result;
    }
    private static double[] cross(double[] left,double[] right,int k,int m,int n) {
        try(var algebra=SpectralLinearAlgebra.open()) {return algebra.multiply(left,false,right,true,k,m,n);}
    }
    /** Inner products of each projected rank-one target covariance with every nuisance component. */
    private double[][] features(double[][] rows,double[] packed) {
        double[][] result=new double[rows.length][count];
        for (int a=0;a<rows.length;a++) for (int i=0;i<geometry.n;i++) {
            double square=rows[a][i]*rows[a][i];
            result[a][0]+=square*geometry.eigen[i];
            result[a][geometry.residual[i]]+=square;
        }
        if(owner.length>0) {
            double[] products=cross(packed,columns,rows.length,owner.length,geometry.n);
            for(int a=0;a<rows.length;a++)for(int b=0;b<owner.length;b++) {
                double v=products[a*owner.length+b];
                result[a][owner[b]]+=v*v;
            }
        }
        return result;
    }

    Tile tile(double[][] centered) {
        double[][] rows=geometry.rotateRows(centered);
        for (double[] row:rows) QConditionalSkatNull.project(geometry,row);
        double[] packed=flat(rows,geometry.n);
        return new Tile(rows.length,cross(packed,packed,rows.length,rows.length,geometry.n),features(rows,packed));
    }
    final class Tile {
        private final int width;
        private final double[] cross;
        private final double[][] products;
        private Tile(int width,double[] cross,double[][] products) {
            this.width=width;this.cross=cross;this.products=products;
        }
        boolean distinguishable(int[] indices,double[] weights) {
            if(indices.length==0)return false;
            double maximum=0;
            for(double w:weights)maximum=Math.max(maximum,w);
            double[] h=new double[norm.length];
            double size=0;
            for(int a=0;a<indices.length;a++) {
                double w=weights[a]/maximum;
                int row=indices[a];
                for(int j=0;j<h.length;j++)h[j]+=w*w*products[row][first+j];
                for(int b=0;b<=a;b++) {
                    double v=w*(weights[b]/maximum)*cross[row*width+indices[b]];
                    size+=(a==b?1:2)*v*v;
                }
            }
            if(size==0)return false;
            if(!Double.isFinite(size))throw new ArithmeticException("Invalid candidate kernel norm");
            for(int j=0;j<h.length;j++) h[j]=h[j]/Math.sqrt(size)/norm[j];
            // Squared distance from the normalized candidate covariance to the nuisance covariance span.
            for(int i=0;i<h.length;i++) {
                for(int j=0;j<i;j++)h[i]-=factor.l[i][j]*h[j];
                h[i]/=factor.l[i][i];
            }
            double remaining=1-dot(h,h);
            if(!Double.isFinite(remaining) || remaining < -1e-7)
                throw new ArithmeticException("Unresolved conditional kernel identifiability");
            return remaining>RELATIVE_GRAM_TOLERANCE;
        }
    }
}
