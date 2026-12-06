/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class QConditionalCovarianceProvenanceTest {
    @Test void interruptedPairUsesOriginalAuditForRecoveredResults(@TempDir Path root)throws Exception {
        var config=QPooledConditionalPipelineTest.config(root);
        config.set("conditional_covariance","fixed-null");
        config.set("conditional_p","0.001");
        QPooledConditionalPipelineTest.run(config);
        Path output=root.resolve("out.csv"),audit=Path.of(output+".conditional.tsv");
        byte[] coldRows=Files.readAllBytes(output),coldAudit=Files.readAllBytes(audit);
        assertTrue(Files.readAllLines(output).stream().skip(1).allMatch(row->row.endsWith(",false,1,1")));
        assertTrue(Files.readAllLines(output).size()>1);

        // Restore the state between the audit and result commits. Keep the signed audit and shared nulls.
        Path checkpoint=Path.of(output+".conditional-checkpoint"),original=root.resolve("completed");
        Files.move(checkpoint,original);
        String signature=QAnalysisCheckpoint.storedSignature(original);
        try(var emptyResults=QPooledResultCheckpoint.open(checkpoint,signature,2,false)) {
            assertFalse(emptyResults.isComplete(0));
        }
        Files.move(original.resolve("audit"),checkpoint.resolve("audit"));
        config.set("resume","true");
        QPooledConditionalPipelineTest.run(config);
        assertArrayEquals(coldRows,Files.readAllBytes(output));
        assertArrayEquals(coldAudit,Files.readAllBytes(audit));
    }

    @Test void skippedTraitReportsAnAttemptOnlyWhenBaselineFitRan(@TempDir Path root)throws Exception {
        var config=QPooledConditionalPipelineTest.config(root);
        config.set("conditional_covariance","fixed-null");
        config.set("unestimable_trait_patterns","skip");
        Path phenotype=root.resolve("y.csv");
        var rows=Files.readAllLines(phenotype);
        int samples=rows.get(0).split(",").length-1;
        rows.set(1,"full.1"+",1".repeat(samples));
        rows.set(2,"missing.1,1"+",".repeat(samples-1));
        Files.write(phenotype,rows);
        QPooledConditionalPipelineTest.run(config);
        var audit=Files.readAllLines(root.resolve("out.csv.conditional.tsv"));
        assertTrue(audit.get(1).contains("unestimable:"));
        assertTrue(audit.get(1).endsWith("\tNA\t1\t1"),audit.get(1));
        assertTrue(audit.get(2).contains("unestimable:"));
        assertTrue(audit.get(2).endsWith("\tNA\t0\t0"),audit.get(2));
    }
}
