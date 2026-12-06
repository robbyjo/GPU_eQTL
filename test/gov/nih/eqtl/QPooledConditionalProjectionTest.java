/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class QPooledConditionalProjectionTest {
    @Test void anImplicitInterceptPreservesSmallContrastsWithALargeOffset()throws Exception {
        var d=QPooledPedigreeModelTest.data();double[][] x=new double[96][2];
        double[] constant=new double[96],y=new double[96];
        for(int i=0;i<96;i++){x[i][i%2]=10;constant[i]=1;y[i]=1e14+d.y()[i];}
        var model=QPooledPedigreeModelTest.model(new QPooledPedigreeModelTest.Data(x,y,d.g(),d.group(),d.ids()));
        var base=model.geometry(java.util.stream.IntStream.range(0,96).toArray());
        var implicit=base.conditioned(new double[][]{d.g()});
        var explicit=base.conditionedOnCis(new double[][]{d.g(),constant},true);
        var reference=explicit.fit(y);
        var actual=assertDoesNotThrow(()->implicit.fit(y),"Equivalent fixed-effect spaces must preserve the same representable response contrasts");
        assertArrayEquals(reference.variance,actual.variance,2e-6);
        assertEquals(reference.logLik,actual.logLik,2e-7);
        // Reported joint genotype effects must retain the same translation invariance.
        var locus=QPooledConditionalRunner.memoryLocus(new String[]{"g"},new double[][]{d.g()},base);
        var selection=new QPooledConditionalRunner.Selection(List.of(0),List.of(),Map.of(),Map.of(),"complete",0,0,0,"",actual);
        double[] centered=Arrays.stream(y).map(value->value-y[0]).toArray();
        double[] joint=QPooledConditionalRunner.jointEffects(base,y,locus,selection)[0];
        double[] expected=QPooledConditionalRunner.jointEffects(base,centered,locus,selection)[0];
        assertArrayEquals(expected,joint,2e-9,"Joint effects, SE and Wald log10P must preserve representable contrasts");
    }

    @Test void explainedNonconstantResponsesCannotGenerateRoundoffSignals()throws Exception {
        var d=QPooledPedigreeModelTest.data();
        var base=QPooledPedigreeModelTest.model(d).geometry(java.util.stream.IntStream.range(0,96).toArray());
        var conditional=base.conditioned(new double[][]{d.g()});
        for(double scale:new double[]{1e-100,1,1e100}) {
            double[] y=new double[96];
            for(int i=0;i<96;i++)y[i]=scale*(4+2*d.g()[i]+.3*d.x()[i][3]+1e-15*d.y()[i]);
            var error=assertThrows(QPooledPedigreeModel.Unestimable.class,()->conditional.fit(y));
            assertTrue(error.getMessage().contains("FP64 projection"));
        }
        // A nonconstant nuisance response is explained even if the appended SNP has no effect.
        double[] nuisance=new double[96];for(int i=0;i<96;i++)nuisance[i]=3+2*d.x()[i][3];
        assertThrows(QPooledPedigreeModel.Unestimable.class,()->conditional.fit(nuisance));
    }

    @Test void genuineSmallResidualsRetainScaleAndInterceptTranslationInvariance()throws Exception {
        var d=QPooledPedigreeModelTest.data();
        var base=QPooledPedigreeModelTest.model(d).geometry(java.util.stream.IntStream.range(0,96).toArray());
        var conditional=base.conditioned(new double[][]{d.g()});
        double[] y=new double[96],g=new double[96];
        for(int i=0;i<96;i++){y[i]=2*d.g()[i]+1e-5*d.y()[i];g[i]=Math.sin((i+1)*.613);}
        double[] rotated=conditional.rotate(g);var fit=conditional.fit(y);var expected=fit.score(rotated,fit.products(rotated));
        assertTrue(expected.status().equals("ok"));
        for(double scale:new double[]{1e-100,1,1e100})for(double offset:new double[]{0,64}) {
            double[] shifted=Arrays.stream(y).map(v->scale*(v+offset)).toArray();var actual=conditional.fit(shifted);
            var score=actual.score(rotated,actual.products(rotated));
            assertEquals(expected.log10P(),score.log10P(),2e-5);
            assertEquals(expected.beta(),score.beta()/scale,2e-10);
            assertEquals(fit.logLik-(conditional.n-conditional.p)*Math.log(scale),actual.logLik,2e-4);
            assertTrue(actual.maximumScore<=1e-6);
        }
    }

    @Test void fixedCisAndNestedTransUseTheSameProjectionGuard()throws Exception {
        var d=QPooledPedigreeModelTest.data();
        var base=QPooledPedigreeModelTest.model(d).geometry(java.util.stream.IntStream.range(0,96).toArray());
        double[] explained=d.g().clone(),second=new double[96];for(int i=0;i<96;i++)second[i]=Math.sin((i+1)*.613);
        var cis=base.conditionedOnCis(new double[][]{d.g()},false);
        assertThrows(QPooledPedigreeModel.Unestimable.class,()->cis.fit(explained));
        assertThrows(QPooledPedigreeModel.Unestimable.class,()->cis.conditioned(new double[][]{second}).fit(explained));
    }

    @Test void aDesignWithoutAnInterceptDoesNotCenterTheResponse()throws Exception {
        var d=QPooledPedigreeModelTest.data();double[][] x=new double[96][1],full=new double[96][2];
        double[] y=new double[96];
        for(int i=0;i<96;i++){x[i][0]=Math.sin((i+1)*.613);full[i][0]=x[i][0];full[i][1]=d.g()[i];y[i]=4+d.y()[i];}
        var model=QPooledPedigreeModelTest.model(new QPooledPedigreeModelTest.Data(x,y,d.g(),d.group(),d.ids()));
        var fresh=QPooledPedigreeModelTest.model(new QPooledPedigreeModelTest.Data(full,y,d.g(),d.group(),d.ids()));
        int[] mask=java.util.stream.IntStream.range(0,96).toArray();
        var conditional=model.geometry(mask).conditioned(new double[][]{d.g()}).fit(y);var reference=fresh.geometry(mask).fit(y);
        assertArrayEquals(reference.variance,conditional.variance,2e-6);assertEquals(reference.logLik,conditional.logLik,2e-7);
        var base=model.geometry(mask);
        var locus=QPooledConditionalRunner.memoryLocus(new String[]{"g"},new double[][]{d.g()},base);
        var fit=base.conditioned(new double[][]{locus.raw(0)}).fit(y);
        var selection=new QPooledConditionalRunner.Selection(List.of(0),List.of(),Map.of(),Map.of(),"complete",0,0,0,"",fit);
        double[] joint=QPooledConditionalRunner.jointEffects(base,y,locus,selection)[0];
        double[] rotatedY=base.rotate(y),rotatedG=locus.rotated(0,1)[0];
        double xx=0,xg=0,gg=0,xy=0,gy=0;
        for(int i=0;i<96;i++) {
            double w=fit.weights[i],q=base.q[i][0],g=rotatedG[i],v=rotatedY[i]/fit.responseScale;
            xx+=w*q*q;xg+=w*q*g;gg+=w*g*g;xy+=w*q*v;gy+=w*g*v;
        }
        double information=gg-xg*xg/xx;
        assertEquals((gy-xg*xy/xx)/information*fit.responseScale,joint[0],2e-7);
        assertEquals(fit.responseScale/Math.sqrt(information),joint[1],2e-7);
    }

    @Test void equivalentInterceptBasesShareNormalizationAndCacheIdentity()throws Exception {
        var d=QPooledPedigreeModelTest.data();double[][] x=new double[96][2];double[] constant=new double[96];
        for(int i=0;i<96;i++){x[i][i%2]=10;constant[i]=1;}
        var model=QPooledPedigreeModelTest.model(new QPooledPedigreeModelTest.Data(x,d.y(),d.g(),d.group(),d.ids()));
        var base=model.geometry(java.util.stream.IntStream.range(0,96).toArray());
        var implicit=base.conditioned(new double[][]{d.g()});
        var explicit=base.conditionedOnCis(new double[][]{d.g(),constant},true);
        // Both encodings span an intercept; QR removes the redundant explicit one.
        assertEquals(implicit.logR,explicit.logR,0);assertEquals(implicit.p,explicit.p);
        for(int i=0;i<96;i++)assertArrayEquals(implicit.q[i],explicit.q[i],0);
        assertEquals(implicit.nullCacheKey("centering-context",d.y()),explicit.nullCacheKey("centering-context",d.y()));
        var a=implicit.fit(d.y());var b=explicit.fit(d.y());
        assertArrayEquals(a.variance,b.variance,0);assertEquals(a.logLik,b.logLik,0);
    }
}
