/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.*;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class QAnalysisPathsTest {
    @TempDir Path root;

    private void validate(Map<String, String> options, Path variantQc, Path missingness) throws Exception {
        Map<String, String> values = new HashMap<>(options);
        values.put("ini.path", root + java.io.File.separator);
        values.put("output_file", root.resolve("results").toString());
        QAnalysisPaths.validate(new QeQTLAnalysisConfig(values), "g.csv", "e.csv", null,
            null, variantQc, missingness, null);
    }

    @Test void rejectsReportsInsidePooledStateAndRetainedEvidence() {
        for (boolean conditional : List.of(true, false)) {
            var options = Map.of("mixed_model", "score", "mixed_null_fitter", "pedigree-block",
                "conditional_cis", Boolean.toString(conditional));
            String base = conditional ? "results.conditional-checkpoint" : "results.pooled-checkpoint";
            for (String suffix : List.of("/manifest.properties", "/audit/trait-digests.bin",
                    ".uncommitted/audit/evidence", ".owner.lock")) {
                Path report = root.resolve(base + suffix);
                assertThrows(IllegalArgumentException.class, () -> validate(options, null, report), report.toString());
            }
        }
    }

    @Test void rejectsSetAuditOverwritingPooledSkatParts() {
        var options = Map.of("mixed_model", "score", "mixed_null_fitter", "pedigree-block",
            "analysis", "skat", "set_audit_output", root.resolve("results.pooled-skat-checkpoint/parts.zip").toString());
        assertThrows(IllegalArgumentException.class, () -> validate(options, null, root.resolve("qc")));
    }

    @Test void protectsMixedStreamedAndPatternCheckpoints() throws Exception {
        assertThrows(IllegalArgumentException.class, () -> validate(Map.of("mixed_model", "score"),
            null, root.resolve("results.mixed-checkpoint/block-00000000.part")));
        assertThrows(IllegalArgumentException.class, () -> validate(Map.of("genotype_block_rows", "4"),
            null, root.resolve("results.checkpoint/manifest.properties")));
        Path checkpoint = root.resolve("custom");
        var options = Map.of("trait_missing", "pattern", "checkpoint_dir", checkpoint.toString());
        assertThrows(IllegalArgumentException.class, () -> validate(options, null,
            root.resolve("custom.pattern-qc/manifest.properties")));
        validate(options, null, root.resolve("custom.backup/report.tsv"));
        assertFalse(Files.exists(checkpoint));
    }

    @Test void protectsVariantQcPartsWhileAllowingSiblingReports() throws Exception {
        var options = Map.of("variant_qc_checkpoint", root.toString(), "preprocess_only", "true");
        Path state = root.resolve("a5".repeat(32));
        Path qc = root.resolve("qc.tsv");
        assertThrows(IllegalArgumentException.class, () -> validate(options, qc, state.resolve("manifest.properties")));
        assertThrows(IllegalArgumentException.class, () -> validate(options, state.resolve("part-00000000.tsv"), qc));
        validate(options, qc, root.resolve("missingness.tsv"));
        assertFalse(Files.exists(state));
    }

    @Test void protectsExplicitCheckpointWithoutAssociationOutput() throws Exception {
        Path checkpoint = root.resolve("previous-run");
        for (String mode : List.of("validate_only", "preprocess_only", "inspect_missingness")) {
            var config = new QeQTLAnalysisConfig(new HashMap<>(Map.of(
                "ini.path", root + java.io.File.separator, mode, "true", "checkpoint_dir", checkpoint.toString())));
            assertNull(config.getOutputFilename());
            var failure = assertThrows(IllegalArgumentException.class, () -> QAnalysisPaths.validate(config,
                "g.csv", "e.csv", null, null, null, checkpoint.resolve("manifest.properties"), null), mode);
            assertTrue(failure.getMessage().contains("overlaps analysis checkpoint"), failure::getMessage);
            QAnalysisPaths.validate(config, "g.csv", "e.csv", null, null, null, root.resolve("qc.tsv"), null);
        }
        assertFalse(Files.exists(checkpoint));
    }
}
