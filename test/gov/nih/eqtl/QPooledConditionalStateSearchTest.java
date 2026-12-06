/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.atomic.AtomicInteger;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.Assumptions;
import org.junit.jupiter.api.io.TempDir;
import gov.nih.gpu.*;

class QPooledConditionalStateSearchTest {
    @Test void noRemainingEstimableVariantIsAValidStopAtPThresholdOne()throws Exception {
        var d=QPooledPedigreeModelTest.data();
        var base=QPooledPedigreeModelTest.model(d).geometry(java.util.stream.IntStream.range(0,96).toArray());
        var locus=QPooledConditionalRunner.memoryLocus(new String[]{"selected","alias"},new double[][]{d.g(),d.g()},base);
        var fit=base.fit(d.y());double[] g=locus.rotated(0,1)[0];var a=fit.score(g,fit.products(g));
        var cycle=new QPooledConditionalRunner.Selection(List.of(0),List.of(new QPooledConditionalRunner.Hit(0,a,fit)),Map.of(0,a.log10P()),Map.of(0,1),"selection-cycle",Double.NaN,1,1,"add:selected:"+a.log10P(),null);
        var result=QPooledConditionalRunner.searchCycleSelections("exhausted-at-one",base,d.y(),locus,null,null,false,20,0,cycle,4);
        assertEquals("complete",result.status(),"A full scan with only a collinear alias is exhausted even at conditional P=1");
        assertEquals(List.of(0),result.selected());assertEquals(0,result.remainingLog10P());
        assertTrue(result.trace().endsWith("cycle-state-full-locus-verified"));
    }

    @Test void theBoundedUnionOfPreviouslyAdmittedVariantsIsAlsoRefined()throws Exception {
        var old=model("selection-cycle",List.of(0),Double.NaN);
        var primary=new QPooledConditionalRunner.Selection(old.selected(),old.finalTests(),Map.of(0,-9.0,1,-10.0),Map.of(0,1,1,2),old.status(),old.remainingLog10P(),old.fits(),old.scans(),old.trace(),null);
        var seen=new ArrayList<List<Integer>>();
        var result=QPooledConditionalRunner.searchCycleStates(primary,2,20,-7,request->{seen.add(request.selected());return new QPooledConditionalRunner.StateExpansion(model(request.selected().size()==2?"complete":"selection-cycle",List.of(1),request.selected().size()==2?-2:-20),List.of());});
        assertEquals(List.of(List.of(0),List.of(0,1)),seen);assertEquals("complete",result.status());
        assertEquals(List.of(1),result.selected());
        seen.clear();QPooledConditionalRunner.searchCycleStates(primary,2,1,-7,request->{seen.add(request.selected());return new QPooledConditionalRunner.StateExpansion(model("selection-cycle",List.of(0),-20),List.of());});
        assertEquals(List.of(List.of(0)),seen,"A union larger than the original signal cap is never fitted");
    }
    @Test void manyAliasesCannotConsumeAllAlternativeBranches()throws Exception {
        var d=QPooledPedigreeModelTest.data();var base=QPooledPedigreeModelTest.model(d).geometry(java.util.stream.IntStream.range(0,96).toArray());
        Random random=new Random(20261202);double[] first=new double[96],second=new double[96],proxy=new double[96],y=new double[96];
        for(int i=0;i<96;i++){first[i]=random.nextInt(3);second[i]=random.nextInt(3);proxy[i]=first[i]+second[i]+.6*random.nextGaussian();y[i]=3*(first[i]+second[i])+.05*random.nextGaussian();}
        var preliminary=QPooledConditionalRunner.memoryLocus(new String[]{"proxy","first","second"},new double[][]{proxy,first,second},base);
        var conditional=base.conditioned(new double[][]{preliminary.raw(0)}).fit(y);
        double[] a=preliminary.rotated(1,1)[0],b=preliminary.rotated(2,1)[0];
        boolean firstStronger=conditional.score(a,conditional.products(a)).log10P()<conditional.score(b,conditional.products(b)).log10P();
        double[][] g=new double[34][];String[] ids=new String[34];g[0]=proxy;ids[0]="proxy";
        for(int j=1;j<33;j++){g[j]=firstStronger?first:second;ids[j]=String.format(java.util.Locale.ROOT,"alias-%03d",j);}
        g[33]=firstStronger?second:first;ids[33]="other-signal";
        var locus=QPooledConditionalRunner.memoryLocus(ids,g,base);var fit=base.fit(y);var r=locus.rotated(0,1)[0];var score=fit.score(r,fit.products(r));
        var cycle=new QPooledConditionalRunner.Selection(List.of(0),List.of(new QPooledConditionalRunner.Hit(0,score,fit)),Map.of(0,score.log10P()),Map.of(0,1),"selection-cycle",Double.NaN,1,1,"add:proxy:"+score.log10P(),null);
        var result=QPooledConditionalRunner.searchCycleSelections("alias-branches",base,y,locus,null,null,false,20,-3,cycle,4);
        assertEquals("complete",result.status(),"Alias copies must not crowd the other significant genotype out of the bounded proposals");
        assertEquals(2,result.selected().size());assertTrue(result.selected().contains(33));assertFalse(result.selected().contains(0));
        assertTrue(result.remainingLog10P()>-3);for(var hit:result.finalTests())assertTrue(hit.association().log10P()<=-3);
    }
    @Test void nativeBackwardBranchesReplaceAProxyAndRecoverBothSignals()throws Exception {
        var d=QPooledPedigreeModelTest.data();
        var base=QPooledPedigreeModelTest.model(d).geometry(java.util.stream.IntStream.range(0,96).toArray());
        Random random=new Random(20261202);double[][] g=new double[3][96];double[] y=new double[96];
        for(int i=0;i<96;i++){g[1][i]=random.nextInt(3);g[2][i]=random.nextInt(3);g[0][i]=g[1][i]+g[2][i]+.6*random.nextGaussian();y[i]=3*(g[1][i]+g[2][i])+.05*random.nextGaussian();}
        var locus=QPooledConditionalRunner.memoryLocus(new String[]{"proxy","signal-1","signal-2"},g,base);
        var fit=base.fit(y);var rotated=locus.rotated(0,1)[0];var a=fit.score(rotated,fit.products(rotated));
        var initial=new QPooledConditionalRunner.Selection(List.of(0),List.of(new QPooledConditionalRunner.Hit(0,a,fit)),Map.of(0,a.log10P()),Map.of(0,1),"selection-cycle",Double.NaN,1,1,"add:proxy:"+a.log10P(),null);
        var result=QPooledConditionalRunner.searchCycleSelections("native-branches",base,y,locus,null,null,false,20,-3,initial,16);
        assertEquals("complete",result.status());assertEquals(List.of(1,2),result.selected());
        assertTrue(result.remainingLog10P()>-3);assertTrue(result.trace().contains("remove:proxy:"));
        for(var hit:result.finalTests()){assertTrue(hit.association().log10P()<=-3);assertTrue(hit.fit().maximumScore<=1e-6);}
        var reference=QPooledConditionalRunner.select("fresh",base,y,locus,-3,20,null,null,false,QPooledConditionalRunner.BackwardPass.FINAL);
        assertEquals(reference.selected(),result.selected());
        for(int i=0;i<2;i++)assertEquals(reference.finalTests().get(i).association().log10P(),result.finalTests().get(i).association().log10P(),2e-8);
    }
    private static QPooledConditionalRunner.Selection model(String status,List<Integer> rows,double remaining) {
        var tests=new ArrayList<QPooledConditionalRunner.Hit>();var forward=new HashMap<Integer,Double>();var order=new HashMap<Integer,Integer>();
        for(int row:rows){tests.add(new QPooledConditionalRunner.Hit(row,new QPooledPedigreeModel.Association(1,.1,100,-9,"ok"),null));forward.put(row,-9.0);order.put(row,row+1);}
        return new QPooledConditionalRunner.Selection(rows,tests,forward,order,status,remaining,1,1,"phase:synthetic-full-locus-scan",null);
    }
    @Test void anAlternativeAdditionCanEscapeAnAddRemoveCycleWithoutDiscardingAnyLocusVariant()throws Exception {
        var cycle=model("selection-cycle",List.of(0),Double.NaN);var visited=new ArrayList<List<Integer>>();
        var result=QPooledConditionalRunner.searchCycleStates(cycle,8,20,-7,request->{
            visited.add(request.selected());
            if(request.selected().equals(List.of(0)))return new QPooledConditionalRunner.StateExpansion(model("selection-cycle",List.of(0),-12),List.of(model("selection-cycle",List.of(0,1),Double.NaN),model("selection-cycle",List.of(0,2),Double.NaN)));
            if(request.selected().contains(1))return new QPooledConditionalRunner.StateExpansion(model("selection-cycle",List.of(0),-12),List.of(model("selection-cycle",List.of(0),Double.NaN)));
            return new QPooledConditionalRunner.StateExpansion(model("complete",List.of(2),-2),List.of());
        });
        assertEquals(List.of(List.of(0),List.of(0,1),List.of(0,2)),visited);assertEquals(List.of(2),result.selected());
        assertEquals("complete",result.status());assertEquals(4,result.fits());assertEquals(4,result.scans());
        assertTrue(result.trace().endsWith("cycle-state-full-locus-verified"));
    }
    @Test void budgetExhaustionDoesNotConvertAContinuingFullLocusSignalIntoCompletion()throws Exception {
        var primary=model("selection-cycle",List.of(0),Double.NaN);var count=new AtomicInteger();
        var result=QPooledConditionalRunner.searchCycleStates(primary,2,20,-7,request->{
            int row=count.incrementAndGet();return new QPooledConditionalRunner.StateExpansion(model("complete",List.of(row),-20),List.of(model("selection-cycle",List.of(row+1),Double.NaN)));
        });
        assertEquals(2,count.get());assertEquals("selection-cycle",result.status());assertEquals(primary.selected(),result.selected());assertTrue(Double.isNaN(result.remainingLog10P()));
    }
    @Test void nonsignificantFinalTestsNonfiniteStopsAndCapsCannotBeAccepted()throws Exception {
        var primary=model("selection-cycle",List.of(0),Double.NaN);
        for(var invalid:List.of(model("complete",List.of(1,2),0),model("complete",List.of(1),Double.NaN),model("limit-reached",List.of(1),-20))) {
            var result=QPooledConditionalRunner.searchCycleStates(primary,1,1,-7,request->new QPooledConditionalRunner.StateExpansion(invalid,List.of()));
            assertEquals("selection-cycle",result.status());
        }
        var weak=new QPooledConditionalRunner.Selection(List.of(1),List.of(new QPooledConditionalRunner.Hit(1,new QPooledPedigreeModel.Association(0,1,0,0,"ok"),null)),Map.of(1,-9.0),Map.of(1,1),"complete",0,1,1,"",null);
        assertEquals("selection-cycle",QPooledConditionalRunner.searchCycleStates(primary,1,20,-7,request->new QPooledConditionalRunner.StateExpansion(weak,List.of())).status());
        var atOne=model("complete",List.of(1),0);
        assertEquals("selection-cycle",QPooledConditionalRunner.searchCycleStates(primary,1,20,0,request->new QPooledConditionalRunner.StateExpansion(atOne,List.of(),false)).status(),"An estimable P=1 association still meets the inclusive P=1 entry threshold");
        var nonfinite=model("complete",List.of(1),Double.NaN);
        assertEquals("selection-cycle",QPooledConditionalRunner.searchCycleStates(primary,1,20,0,request->new QPooledConditionalRunner.StateExpansion(nonfinite,List.of(),true)).status(),"An exhaustion flag cannot validate nonfinite stopping evidence");
    }
    @Test void proposalFitFailuresRetainCountersAndDoNotMaskUnexpectedFailures()throws Exception {
        var primary=model("selection-cycle",List.of(0),Double.NaN);
        var failed=QPooledConditionalRunner.searchCycleStates(primary,1,20,-7,request->{throw new QPooledConditionalRunner.UnestimableRestart(3,2,"phase:failed-proposal",new ArithmeticException("Pooled REML did not converge"));});
        assertEquals(4,failed.fits());assertEquals(3,failed.scans());assertEquals("selection-cycle",failed.status());
        assertThrows(java.io.IOException.class,()->QPooledConditionalRunner.searchCycleStates(primary,1,20,-7,request->{throw new java.io.IOException("Input changed");}));
    }
    @Test void defaultsAndCheckpointGuardsArePreserved(@TempDir Path root)throws Exception {
        assertEquals(0,new QeQTLAnalysisConfig(Map.of()).getConditionalCycleSearchStates());
        for(String n:List.of("-1","1025"))assertThrows(IllegalArgumentException.class,()->new QeQTLAnalysisConfig(Map.of("conditional_cycle_search_states",n)).getConditionalCycleSearchStates());
        assertThrows(IllegalArgumentException.class,()->QeQTLCommandLine.parse(new String[]{"--conditional-cycle-search-states","16"}));
        var config=QPooledConditionalPipelineTest.config(root);QPooledConditionalPipelineTest.run(config);
        var output=root.resolve("out.csv");byte[] old=Files.readAllBytes(output);
        config.set("resume","true");config.set("conditional_cycle_search_states","0");assertThrows(java.io.IOException.class,()->QPooledConditionalPipelineTest.run(config));assertArrayEquals(old,Files.readAllBytes(output));
        config.set("conditional_cycle_search_states","16");assertThrows(java.io.IOException.class,()->QPooledConditionalPipelineTest.run(config));assertArrayEquals(old,Files.readAllBytes(output));
        config.set("resume","false");config.set("output_file",root.resolve("search.csv").toString());QPooledConditionalPipelineTest.run(config);assertArrayEquals(old,Files.readAllBytes(root.resolve("search.csv")));
    }
    @Test void fixedCisStateSearchCpuMatchesFreshScalarModels()throws Exception {checkFixedCisBackend(new gov.nih.gpu.cpu.CpuBackend());}
    @Test void fixedCisStateSearchCudaMatchesFreshScalarModels()throws Exception {checkFixedCisBackend(new gov.nih.gpu.cuda.CudaGpuBackend());}
    @Test void fixedCisStateSearchOpenClMatchesFreshScalarModels()throws Exception {checkFixedCisBackend(new gov.nih.gpu.opencl.JoclGpuBackend());}
    private void checkFixedCisBackend(GpuBackend backend)throws Exception {
        List<GpuDevice> devices;
        try{devices=new GpuRuntime(backend).getGpuDevices(true,true);}catch(RuntimeException|LinkageError error){Assumptions.abort("Runtime unavailable: "+error);return;}
        Assumptions.assumeFalse(devices.isEmpty(),"No eligible backend");
        var d=QPooledPedigreeModelTest.data();var model=QPooledPedigreeModelTest.model(d);
        Random random=new Random(20261202);double[][] all=new double[3][96];double[] response=new double[96],cis=new double[96];
        for(int i=0;i<96;i++) {
            all[1][i]=random.nextInt(3);all[2][i]=random.nextInt(3);all[0][i]=all[1][i]+all[2][i]+.6*random.nextGaussian();
            cis[i]=Math.sin((i+1)*.713);response[i]=3*(all[1][i]+all[2][i])+.05*random.nextGaussian()+2*cis[i];
        }
        try(var pool=new GpuContextPool(new GpuContext[]{devices.get(0).openContext()})) {
            QPooledScoreRunner.compile(pool);
            for(boolean missing:new boolean[]{false,true}) {
                int[] mask=java.util.stream.IntStream.range(0,96).filter(i->!missing||i!=7&&i!=52).toArray();
                double[] y=Arrays.stream(mask).mapToDouble(i->response[i]).toArray(),fixed=Arrays.stream(mask).mapToDouble(i->cis[i]).toArray();
                double[][] g=Arrays.stream(all).map(row->Arrays.stream(mask).mapToDouble(i->row[i]).toArray()).toArray(double[][]::new);
                var base=model.geometry(mask).conditionedOnCis(new double[][]{fixed},false);
                var locus=QPooledConditionalRunner.memoryLocus(new String[]{"proxy","trans-1","trans-2"},g,base);
                var fit=base.fit(y);double[] rotated=locus.rotated(0,1)[0];var a=fit.score(rotated,fit.products(rotated));
                var cycle=new QPooledConditionalRunner.Selection(List.of(0),List.of(new QPooledConditionalRunner.Hit(0,a,fit)),Map.of(0,a.log10P()),Map.of(0,1),"selection-cycle",Double.NaN,1,1,"add:proxy:"+a.log10P(),null);
                var actual=QPooledConditionalRunner.searchCycleSelections("fixed-cis-state",base,y,locus,pool,null,false,20,-3,cycle,16);
                var reference=QPooledConditionalRunner.select("fresh-fixed-cis",base,y,locus,-3,20,null,null,false,QPooledConditionalRunner.BackwardPass.FINAL);
                assertEquals("complete",actual.status());assertEquals(List.of(1,2),actual.selected());assertEquals(reference.selected(),actual.selected());
                assertEquals(8,base.p);assertEquals(10,actual.jointFit().geometry.p);
                assertTrue(actual.remainingLog10P()>-3);
                for(int j=0;j<2;j++) {
                    var expected=reference.finalTests().get(j).association();var got=actual.finalTests().get(j).association();
                    assertEquals(9,actual.finalTests().get(j).fit().geometry.p);
                    assertEquals(expected.beta(),got.beta(),2e-7);assertEquals(expected.se(),got.se(),2e-7);assertEquals(expected.log10P(),got.log10P(),2e-7);
                }
            }
            System.out.println("CONDITIONAL_STATE_SEARCH_PASS "+backend.getName()+" "+devices.get(0).getName()+" driver="+devices.get(0).getDriverVersion());
        }
    }
}
