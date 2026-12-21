/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import gov.nih.eqtl.settest.QSetMatrixOperations;
import java.util.Arrays;
import java.util.List;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class QConditionalSkatRankTest {
    private static final int N=24;

    private static QPooledPedigreeModel.Fit baseline(double[] y) throws Exception {
        var d=QPooledPedigreeModelTest.data();
        double[][] x=new double[d.ids().length][1];
        String[] groups=new String[x.length];
        for (int i=0;i<x.length;i++) {x[i][0]=1;groups[i]=i==0?"FHS":"U";}
        var model=QPooledPedigreeModelTest.model(new QPooledPedigreeModelTest.Data(x,d.y(),d.g(),groups,d.ids()));
        return model.geometry(IntStream.rangeClosed(1,N).toArray()).fit(y);
    }

    private static double[] contrast(int carrier) {
        double[] row=new double[N];
        Arrays.fill(row,-1./N);
        row[carrier]+=1;
        return row;
    }

    @Test void oppositeEffectAllelesCannotTurnCenteringRoundoffIntoAnExtraCovariate() throws Exception {
        double[] dosage=new double[N];
        dosage[4]=1;
        int[] mask=IntStream.range(0,N).toArray();
        // Two distinct variants have identical calls and opposite effect alleles.
        // Before centering, their equal-weight burden is exactly two for every sample.
        double[] alt=QPooledSkatTile.centered(dosage,mask,true,QMissingValuePolicy.MEAN);
        double[] ref=QPooledSkatTile.centered(dosage,mask,false,QMissingValuePolicy.MEAN);
        double[] y=IntStream.range(0,N).mapToDouble(i->Math.sin(i*.8)+2*alt[i]).toArray();
        var base=baseline(y);
        try(var ops=new QSetMatrixOperations(null)) {
            double[][] target={alt};
            double[] expected=base.skatResiduals(target,ops)[0];
            for(double unit:new double[]{1,1e-20,1e20}) {
                var pair=new QConditionalSkatNull.Window("pair",new double[][]{alt,ref},new double[]{unit,unit});
                var fit=QConditionalSkatNull.fit("burden",base,y,List.of(pair));
                assertEquals(0,fit.rank(),"A constant burden adds no fixed effect");
                assertArrayEquals(expected,fit.residuals(target,ops)[0],0);
                assertArrayEquals(base.skatResponse(),fit.response(),0);
                var unequal=new QConditionalSkatNull.Window("pair",pair.dosages(),new double[]{unit,unit*(1+1e-10)});
                assertEquals(1,QConditionalSkatNull.fit("burden",base,y,List.of(unequal)).rank(),
                    "A small but resolved weight difference keeps the singleton direction");
            }
        }
    }

    @Test void fractionalRefBurdenRespectsMaskedMissingnessAndEffectAlleleZeroFill() {
        double[] dosage={0.001,0,Double.NaN,0};
        int[] mask={3,0,2,1}, complete={3,0,1};
        for (var policy:List.of(QMissingValuePolicy.ERROR,QMissingValuePolicy.MEAN,QMissingValuePolicy.ZERO)) {
            int[] observed=policy==QMissingValuePolicy.MEAN ? mask : complete;
            double[] alt=QPooledSkatTile.centered(dosage,observed,true,policy);
            double[] ref=QConditionalSkatData.centeredBurdenRef(dosage,observed,policy);
            for (int i=0;i<observed.length;i++) assertEquals(-alt[i],ref[i],0);
        }
        assertThrows(IllegalArgumentException.class,
            ()->QConditionalSkatData.centeredBurdenRef(dosage,mask,QMissingValuePolicy.ERROR));
        // With a zero fill in each effect allele, the sum is two only for called samples.
        double[] alt=QPooledSkatTile.centered(dosage,mask,true,QMissingValuePolicy.ZERO);
        double[] ref=QConditionalSkatData.centeredBurdenRef(dosage,mask,QMissingValuePolicy.ZERO);
        for (int i=0;i<mask.length;i++) assertEquals(mask[i]==2 ? -1.5 : 0.5,alt[i]+ref[i],1e-15);
    }

    @Test void changingOneBurdenCovariatesUnitsPreservesBothSelectedDirections() throws Exception {
        double[] a=contrast(4), b=contrast(8);
        double[] y=IntStream.range(0,N).mapToDouble(i->Math.sin(i*.8)+2*b[i]).toArray();
        var base=baseline(y);
        var first=new QConditionalSkatNull.Window("A",new double[][]{a},new double[]{1});
        try(var ops=new QSetMatrixOperations(null)) {
            for (double unit:new double[]{1,1e-20,1e20}) {
                var second=new QConditionalSkatNull.Window("B",new double[][]{b},new double[]{unit});
                var fit=QConditionalSkatNull.fit("burden",base,y,List.of(first,second));
                assertEquals(2,fit.rank(),"A fixed covariate's units cannot remove another independent burden");
                for(double[] row:fit.residuals(new double[][]{a,b},ops))
                    for(double value:row) assertEquals(0,value,0);
            }
        }
    }

    @Test void compressedSvdUsesOriginalDosageColumnCountForRankTolerance() throws Exception {
        int copies=1024;
        double[] a=contrast(2), independent=contrast(6);
        double[] y=IntStream.range(0,N).mapToDouble(i->Math.cos(i*.3)).toArray();
        var base=baseline(y);
        double[] weights=new double[2*copies];
        Arrays.fill(weights,1);
        for(double perturbation:new double[]{1e-13,1e-10}) {
            double[] b=a.clone();
            for(int i=0;i<N;i++)b[i]+=perturbation*independent[i];
            double[][] rows=new double[2*copies][];
            Arrays.fill(rows,0,copies,a);
            Arrays.fill(rows,copies,2*copies,b);
            // Duplicate pairs scale both nonzero singular values by sqrt(copies).
            // The full panel's threshold uses 2048 columns, even after exact pattern compression.
            var window=new QConditionalSkatNull.Window("A",rows,weights);
            var fit=QConditionalSkatNull.fit("svd",base,y,List.of(window));
            assertEquals(perturbation<1e-12?1:2,fit.rank(),"Rank must match the uncompressed conditioning panel");
        }
    }
}
