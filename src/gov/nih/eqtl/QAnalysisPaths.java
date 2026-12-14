/* Copyright 2026 Roby Joehanes; GNU GPL version 3.0. */
package gov.nih.eqtl;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

/** Checks the matrix analysis file destinations before the first QC report is written. */
final class QAnalysisPaths {
    private QAnalysisPaths() { }

    static void validate(QeQTLAnalysisConfig config, String genotype, String expression, String covariates,
            Path index, Path variantQc, Path missingness, QCohortModel.Definitions cohorts) throws IOException {
        List<Path> protectedPaths = new ArrayList<>();
        for (String name : new String[] { genotype, expression, covariates, config.get("ini.file"), config.getCohortModelFilename(),
                config.getPedigreeFilename(), config.getRelationshipMatrixFilename(), config.getRegionsFilename(),
                config.getVariantSetsFilename(), config.getTraitPositionsFilename(), config.getConditionalTraitsFilename(),
                config.getConditionalCisResultsFilename(), config.getConditionalCisAuditFilename(), config.getSkatConditioningWindowsFilename() }) {
            if (name != null) protectedPaths.add(Path.of(name));
        }
        if (index != null) protectedPaths.add(index);
        if (cohorts != null) protectedPaths.addAll(cohorts.covarianceFiles());
        int inputCount = protectedPaths.size();

        List<Path> outputs = new ArrayList<>();
        outputs.add(missingness);
        if (variantQc != null) outputs.add(variantQc);
        String output = config.getOutputFilename();
        if (output != null) outputs.add(Path.of(output));
        if (cohorts != null)
            outputs.add(Path.of(output == null ? config.getCohortModelFilename() + ".audit.tsv" : output + ".cohorts.tsv"));
        if (output != null && !config.getValidateOnly() && !config.getPreprocessOnly() && !config.getInspectMissingness()) {
            if (config.getAnalysisMethod().isSetTest())
                outputs.add(Path.of(config.getSetAuditFilename() == null ? output + ".sets.tsv" : config.getSetAuditFilename()));
            else if (config.getMixedNullFitter().equals("pedigree-block"))
                outputs.add(Path.of(output + (config.isConditionalSelection() ? ".conditional.tsv" : ".pooled.tsv")));
            else if (config.getMixedModel().equals("none") && config.getTraitMissingPolicy() == QMissingValuePolicy.PATTERN) {
                outputs.add(Path.of(output + ".trait-patterns.tsv"));
                outputs.add(Path.of(output + ".pattern-variant-qc.tsv"));
            }
        }
        if (config.getProfileOutputFilename() != null) outputs.add(Path.of(config.getProfileOutputFilename()));
        if (output != null && config.isConditionalSelection()
                && config.getAnalysisMethod() == gov.nih.eqtl.settest.QSetTestMethod.SKAT) {
            Path checkpoint = QConditionalSkatRunner.checkpointDirectory(config);
            Path state = checkpoint.toFile().getCanonicalFile().toPath();
            Path retained = Path.of(checkpoint + ".uncommitted").toFile().getCanonicalFile().toPath();
            Path owner = Path.of(checkpoint + ".owner.lock").toFile().getCanonicalFile().toPath();
            for (Path destination : outputs) {
                Path path = destination.toFile().getCanonicalFile().toPath();
                if (path.startsWith(state) || path.startsWith(retained) || path.equals(owner))
                    throw new IllegalArgumentException("Analysis output " + destination
                        + " overlaps conditional SKAT checkpoint " + checkpoint);
            }
        }
        for (Path destination : outputs) {
            Path canonical = destination.toFile().getCanonicalFile().toPath();
            for (int i = 0; i < protectedPaths.size(); i++) {
                Path other = protectedPaths.get(i);
                if (canonical.equals(other.toFile().getCanonicalFile().toPath())
                        || (Files.exists(destination) && Files.exists(other) && Files.isSameFile(destination, other))) {
                    if (i < inputCount) throw new IOException("Analysis output " + destination + " overlaps input " + other);
                    throw new IllegalArgumentException("Analysis output " + destination + " overlaps output " + other);
                }
            }
            protectedPaths.add(canonical);
        }
    }
}
