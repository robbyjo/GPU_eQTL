/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.atomic.AtomicInteger;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class QPooledConditionalCycleRecoveryTest {
    private static final double CUTOFF=-7;
    private static QPooledConditionalRunner.Selection selection(String status,int row,double p,int fits,int scans) {
        var hit=new QPooledConditionalRunner.Hit(row,new QPooledPedigreeModel.Association(1,.1,100,p,"ok"),null);
        return new QPooledConditionalRunner.Selection(List.of(row),List.of(hit),Map.of(row,p),Map.of(row,1),status,
            status.equals("selection-cycle")?Double.NaN:0,fits,scans,"add:synthetic:"+p,null);
    }
    @Test void aRestrictedCompleteSearchMustFailWhenTheFullLocusStillHasASignal()throws Exception {
        var primary=selection("selection-cycle",0,-8,3,4);AtomicInteger attempts=new AtomicInteger(),full=new AtomicInteger();
        var result=QPooledConditionalRunner.recoverCycle(primary,List.of(0,2),2,CUTOFF,
            excluded->{attempts.incrementAndGet();return selection("complete",excluded+1,-8,excluded==0?5:7,excluded==0?6:8);},
            candidate->{full.incrementAndGet();return new QPooledConditionalRunner.StoppingScan(false,candidate.selected().get(0)==1?-12:-3,0);});
        assertEquals(2,attempts.get());assertEquals(2,full.get());assertEquals(List.of(3),result.selected());
        assertEquals("complete",result.status());assertEquals(-3,result.remainingLog10P());assertEquals(15,result.fits());assertEquals(20,result.scans());
        assertTrue(result.trace().contains("cycle-full-locus-rejected"));assertTrue(result.trace().endsWith("cycle-full-locus-verified"));
    }
    @Test void everyFullLocusFailurePreservesExplicitNonconvergence()throws Exception {
        var primary=selection("selection-cycle",0,-8,3,4);
        var result=QPooledConditionalRunner.recoverCycle(primary,List.of(0),8,CUTOFF,
            excluded->selection("complete",1,-8,5,6),candidate->new QPooledConditionalRunner.StoppingScan(false,-12,0));
        assertEquals("selection-cycle",result.status());assertEquals(primary.selected(),result.selected());assertTrue(Double.isNaN(result.remainingLog10P()));
        assertTrue(result.trace().endsWith("cycle-recovery-exhausted"));
    }
    @Test void nonfiniteStoppingEvidenceIsNeverAccepted()throws Exception {
        var result=QPooledConditionalRunner.recoverCycle(selection("selection-cycle",0,-8,1,1),List.of(0),1,CUTOFF,
            excluded->selection("complete",1,-8,1,1),candidate->new QPooledConditionalRunner.StoppingScan(false,Double.NaN,0));
        assertEquals("selection-cycle",result.status());
    }
    @Test void unsuccessfulOrNonsignificantProposalsNeverReachTheFullScan()throws Exception {
        AtomicInteger full=new AtomicInteger();
        var result=QPooledConditionalRunner.recoverCycle(selection("selection-cycle",0,-8,1,1),List.of(0,1),2,CUTOFF,
            excluded->selection(excluded==0?"limit-reached":"complete",excluded+2,excluded==0?-8:-2,1,1),
            candidate->{full.incrementAndGet();return new QPooledConditionalRunner.StoppingScan(true,0,0);});
        assertEquals(0,full.get());assertEquals("selection-cycle",result.status());
    }
    @Test void noRemainingEstimableVariantIsAnExplicitValidStop()throws Exception {
        var result=QPooledConditionalRunner.recoverCycle(selection("selection-cycle",0,-8,1,1),List.of(0),1,CUTOFF,
            excluded->selection("complete",1,-8,1,1),candidate->new QPooledConditionalRunner.StoppingScan(true,0,0));
        assertEquals("complete",result.status());assertEquals(0,result.remainingLog10P());
    }
    @Test void anUnestimableRestartDoesNotDiscardAnOtherwiseRecoverableTrait()throws Exception {
        var result=QPooledConditionalRunner.recoverCycle(selection("selection-cycle",0,-8,1,1),List.of(0,1),2,CUTOFF,
            excluded->{
                if(excluded==0)throw new QPooledConditionalRunner.UnestimableRestart(2,3,"phase:synthetic-failed-restart",new IllegalArgumentException("Synthetic degenerate proposal"));
                return selection("complete",2,-8,4,5);
            },candidate->new QPooledConditionalRunner.StoppingScan(false,-2,0));
        assertEquals("complete",result.status());assertEquals(List.of(2),result.selected());assertEquals(7,result.fits());assertEquals(10,result.scans());
        assertTrue(result.trace().contains("phase:cycle-restart-unestimable"));
    }
    @Test void zeroRetriesAndNoncyclesKeepTheOriginalSelection()throws Exception {
        var cycle=selection("selection-cycle",0,-8,1,1);var complete=selection("complete",0,-8,1,1);
        QPooledConditionalRunner.CycleRestart unexpected=excluded->{throw new AssertionError("Unexpected restart");};
        QPooledConditionalRunner.FullStoppingScan unexpectedScan=candidate->{throw new AssertionError("Unexpected full scan");};
        assertSame(cycle,QPooledConditionalRunner.recoverCycle(cycle,List.of(0),0,CUTOFF,unexpected,unexpectedScan));
        assertSame(complete,QPooledConditionalRunner.recoverCycle(complete,List.of(0),8,CUTOFF,unexpected,unexpectedScan));
    }
    @Test void retryBudgetAndDistinctCandidateOrderAreEnforced()throws Exception {
        List<Integer> seen=new ArrayList<>();
        QPooledConditionalRunner.recoverCycle(selection("selection-cycle",0,-8,1,1),List.of(0,0,1,2),2,CUTOFF,
            excluded->{seen.add(excluded);return selection("selection-cycle",3,-8,1,1);},candidate->{throw new AssertionError();});
        assertEquals(List.of(0,1),seen);
    }
    @Test void aProposalCannotRetainItsTemporaryExclusion()throws Exception {
        var result=QPooledConditionalRunner.recoverCycle(selection("selection-cycle",0,-8,1,1),List.of(0),1,CUTOFF,
            excluded->selection("complete",0,-8,1,1),candidate->{throw new AssertionError("Invalid proposal reached verification");});
        assertEquals("selection-cycle",result.status());
    }
    @Test void configurationIsBoundedAndRequiresConditionalMode() {
        assertEquals(0,new QeQTLAnalysisConfig(Map.of()).getConditionalCycleRestarts());
        assertEquals(8,new QeQTLAnalysisConfig(Map.of("conditional_cycle_restarts","8")).getConditionalCycleRestarts());
        for(String value:List.of("-1","65"))assertThrows(IllegalArgumentException.class,()->new QeQTLAnalysisConfig(Map.of("conditional_cycle_restarts",value)).getConditionalCycleRestarts());
        assertThrows(IllegalArgumentException.class,()->QeQTLCommandLine.parse(new String[]{"--conditional-cycle-restarts","8"}));
    }
    @Test void optInHasItsOwnCheckpointAndLeavesNoncyclingOutputUnchanged(@TempDir Path root)throws Exception {
        var config=QPooledConditionalPipelineTest.config(root);config.set("conditional_backward","final");
        QPooledConditionalPipelineTest.run(config);Path output=root.resolve("out.csv"),audit=Path.of(output+".conditional.tsv");
        byte[] original=Files.readAllBytes(output),originalAudit=Files.readAllBytes(audit);
        config.set("resume","true");config.set("conditional_cycle_restarts","8");
        assertThrows(java.io.IOException.class,()->QPooledConditionalPipelineTest.run(config));
        assertArrayEquals(original,Files.readAllBytes(output));assertArrayEquals(originalAudit,Files.readAllBytes(audit));
        config.set("resume","false");config.set("output_file",root.resolve("recovery.csv").toString());QPooledConditionalPipelineTest.run(config);
        assertArrayEquals(original,Files.readAllBytes(root.resolve("recovery.csv")));assertArrayEquals(originalAudit,Files.readAllBytes(root.resolve("recovery.csv.conditional.tsv")));
        config.set("resume","true");QPooledConditionalPipelineTest.run(config);
        config.set("conditional_cycle_restarts","4");assertThrows(java.io.IOException.class,()->QPooledConditionalPipelineTest.run(config));
    }
}
