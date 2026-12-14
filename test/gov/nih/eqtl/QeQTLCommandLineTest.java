/* Copyright 2011 Roby Joehanes; GNU GPL version 3.0. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.junit.jupiter.api.Assertions.assertThrows;

import java.nio.file.Files;
import java.nio.file.Path;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class QeQTLCommandLineTest {
    @Test void conditionalSkatSupportsCliAndIniAndRejectsSnpOnlySettings(@TempDir Path directory) throws Exception {
        String[] direct = {"--analysis", "skat", "--mixed-null-fitter", "pedigree-block",
            "--pedigree", "ped.tsv", "--covariates", "cov.csv", "--pedigree-group", "FHS",
            "--residual-group-column", "Cohort", "--pooled-skat-maf-cutoffs", ".01",
            "--conditional-cis", "--mixed-cis-window", "100000", "--trait-positions", "traits.tsv"};
        assertEquals("svd", QeQTLCommandLine.parse(direct).config().getSkatConditioning());
        Path ini = directory.resolve("conditional.ini");
        Files.writeString(ini, "analysis = skat\nmixed_null_fitter = pedigree-block\npedigree_file = ped.tsv\n"
            + "covariate_file = cov.csv\npedigree_group = FHS\nresidual_group_column = Cohort\n"
            + "pooled_skat_maf_cutoffs = .01\nconditional_trans = true\ntrait_positions = positions.tsv\n"
            + "mixed_cis_window = 100000\nskat_conditioning = burden\nskat_conditioning_windows = seeds.tsv\n");
        var config = QeQTLCommandLine.parse(new String[]{ini.toString()}).config();
        assertTrue(config.getConditionalTrans());
        assertEquals("burden", config.getSkatConditioning());
        assertEquals(directory.resolve("positions.tsv").toString(), config.getTraitPositionsFilename());
        assertEquals(directory.resolve("seeds.tsv").toString(), config.getSkatConditioningWindowsFilename());
        String[] overridePath = {"--config", ini.toString(), "--skat-conditioning-windows", "other-seeds.tsv"};
        assertEquals(Path.of("other-seeds.tsv").toAbsolutePath().normalize().toString(),
            QeQTLCommandLine.parse(overridePath).config().getSkatConditioningWindowsFilename());
        String[] kernel = {"--config", ini.toString(), "--skat-conditioning", "kernel"};
        assertEquals("kernel", QeQTLCommandLine.parse(kernel).config().getSkatConditioning());
        for (String[] override : new String[][] {
            {"--skat-conditioning", "leading-pcs"}, {"--conditional-backward", "final"},
            {"--conditional-cycle-restarts", "1"}, {"--conditional-cycle-search-states", "5"},
            {"--conditional-covariance", "fixed-null"}, {"--cis-conditioning", "all"},
            {"--conditional-cis-results", "snps.csv"}, {"--threshold", "pval", "0.01"},
            {"--set-null-fitter", "legacy"}, {"--mixed-trait-batch-size", "2"}, {"--precision", "fp32"}
        }) {
            var args = new java.util.ArrayList<>(java.util.List.of("--config", ini.toString()));
            args.addAll(java.util.List.of(override));
            assertThrows(IllegalArgumentException.class, () -> QeQTLCommandLine.parse(args.toArray(String[]::new)),
                java.util.Arrays.toString(override));
        }
        assertThrows(IllegalArgumentException.class,
            () -> QeQTLCommandLine.parse(new String[]{"--skat-conditioning", "svd"}));
        assertThrows(IllegalArgumentException.class,
            () -> QeQTLCommandLine.parse(new String[]{"--skat-conditioning-windows", "seeds.tsv"}));
    }

    @Test void prespecifiedWindowInputIsProtectedAndItsContentsAreSigned(@TempDir Path directory) throws Exception {
        Path genotype = Files.writeString(directory.resolve("g.csv"), "genotype");
        Path traits = Files.writeString(directory.resolve("y.csv"), "traits");
        Path seeds = Files.writeString(directory.resolve("seeds.tsv"), "Trait_ID\tSet_ID\ny\tB\n");
        var config = new QeQTLAnalysisConfig(java.util.Map.of("genotype_file", genotype.toString(),
            "expression_file", traits.toString(), "skat_conditioning_windows", seeds.toString()));
        config.set("output_file", seeds.toString());
        assertThrows(java.io.IOException.class, () -> QAnalysisPaths.validate(config,
            genotype.toString(), traits.toString(), null, null, null, directory.resolve("qc.csv"), null));
        config.set("output_file", directory.resolve("out.csv").toString());
        int[] columns = {0};
        String original = QMixedModelRunner.signature(config, columns, columns, "conditional-window-test");
        var modified = Files.getLastModifiedTime(seeds);
        Files.writeString(seeds, "Trait_ID\tSet_ID\ny\tC\n");
        Files.setLastModifiedTime(seeds, modified);
        org.junit.jupiter.api.Assertions.assertNotEquals(original,
            QMixedModelRunner.signature(config, columns, columns, "conditional-window-test"));
    }

    @Test void spectralSetNullCanBeSelectedForEverySupportedSetMethod() throws Exception {
        for(String method:new String[]{"burden","skat","skat-o"}) {
            var config=QeQTLCommandLine.parse(new String[]{"--analysis",method,"--pedigree","ped.tsv",
                "--set-null-fitter","spectral"}).config();
            assertEquals("spectral",config.getSetNullFitter());assertEquals("score",config.getMixedModel());
        }
        assertEquals("legacy",QeQTLCommandLine.parse(new String[]{"--analysis","skat","--pedigree","ped.tsv"})
            .config().getSetNullFitter());
        assertTrue(QeQTLCommandLine.usage().contains("--set-null-fitter"));
    }
    @Test void spectralSetNullSupportsLegacyIniAndExplicitOverrides(@TempDir Path directory) throws Exception {
        Path ini=directory.resolve("spectral.ini");
        Files.writeString(ini,"analysis = skat\npedigree_file = pedigree.tsv\nset_null_fitter = spectral\n");
        var config=QeQTLCommandLine.parse(new String[]{ini.toString()}).config();
        assertEquals("spectral",config.getSetNullFitter());
        assertEquals(directory.resolve("pedigree.tsv").toString(),config.getPedigreeFilename());
        assertEquals("legacy",QeQTLCommandLine.parse(new String[]{"--config",ini.toString(),"--set-null-fitter","legacy"})
            .config().getSetNullFitter());
        Files.writeString(ini,"analysis = skat\npedigree_file = pedigree.tsv\n");
        assertEquals("spectral",QeQTLCommandLine.parse(new String[]{"--config",ini.toString(),"--set-null-fitter","spectral"})
            .config().getSetNullFitter());
    }
    @Test void invalidSpectralCliRequestsFailBeforeInputsAreOpened() {
        for(String[] args:new String[][] {
            {"--analysis","skat","--pedigree","ped.tsv","--set-null-fitter","unknown"},
            {"--analysis","skat","--set-null-fitter","spectral"},
            {"--pedigree","ped.tsv","--set-null-fitter","spectral"},
            {"--analysis","skat","--relationship-matrix","grm.tsv","--set-null-fitter","spectral"},
            {"--analysis","skat","--pedigree","ped.tsv","--mixed-model","reml","--set-null-fitter","spectral"},
            {"--analysis","skat","--pedigree","ped.tsv","--covariates","cov.csv","--random-covariates","family","--set-null-fitter","spectral"},
            {"--analysis","skat","--pedigree","ped.tsv","--precision","fp32","--set-null-fitter","spectral"},
            {"--set-null-fitter"}
        })assertThrows(IllegalArgumentException.class,()->QeQTLCommandLine.parse(args));
    }
    @Test void relatedSetIntegrationOptionsRoundTripThroughIni(@TempDir Path directory) throws Exception {
        Path ini = directory.resolve("sets.ini");
        Files.writeString(ini,"analysis = skat-o\nrelationship_matrix = grm.tsv\ntrait_missing = pattern\n"
            +"skat_o_method = integration\nskat_o_relative_tolerance = 0.001\nskat_o_max_evaluations = 65536\n");
        var config = QeQTLCommandLine.parse(new String[]{ini.toString()}).config();
        assertEquals("score",config.getMixedModel()); assertEquals("integration",config.getSkatOMethod());
        assertEquals(directory.resolve("grm.tsv").toString(),config.getRelationshipMatrixFilename());
        assertEquals(.001,config.getSkatORelativeTolerance()); assertEquals(65536,config.getSkatOMaxEvaluations());
        var cli = QeQTLCommandLine.parse(new String[]{"--config",ini.toString(),"--relationship-matrix","other.tsv","--skat-o-method","simulation"}).config();
        assertEquals(Path.of("other.tsv").toAbsolutePath().toString(),cli.getRelationshipMatrixFilename());
        assertEquals("simulation",cli.getSkatOMethod());
        assertThrows(IllegalArgumentException.class,()->QeQTLCommandLine.parse(new String[]{"--config",ini.toString(),"--mixed-model","reml"}));
        assertThrows(IllegalArgumentException.class,()->QeQTLCommandLine.parse(new String[]{"--config",ini.toString(),"--pedigree","ped.tsv"}));
    }
    @Test
    void parsesSetTestOptions() throws Exception {
        QeQTLCommandLine.Result parsed = QeQTLCommandLine.parse(new String[] {
            "--genotype", "genotype.csv", "--expression", "traits.csv",
            "--output", "burden.csv", "--analysis", "burden",
            "--variant-sets", "sets.tsv", "--set-max-maf", "0.01",
            "--set-min-mac", "2", "--set-absent-variant", "skip",
            "--set-degenerate", "skip", "--skat-o-rho-grid", "0,0.5,1",
            "--skat-o-simulations", "999", "--skat-o-seed", "71",
            "--set-block-size", "12"});
        assertEquals("burden", parsed.config().getAnalysisMethod().optionName());
        assertTrue(parsed.config().getVariantSetsFilename().endsWith("sets.tsv"));
        assertEquals(0.01, parsed.config().getSetMaximumMaf());
        assertEquals(2.0, parsed.config().getSetMinimumMac());
        assertEquals("skip", parsed.config().getSetAbsentVariantPolicy());
        assertArrayEquals(new double[] {0, 0.5, 1}, parsed.config().getSkatORhoGrid());
        assertEquals(999, parsed.config().getSkatOSimulations());
        assertEquals(71, parsed.config().getSkatOSeed());
        assertEquals(12, parsed.config().getSetBlockSize());

        QeQTLCommandLine.Result automatic = QeQTLCommandLine.parse(new String[] {
            "--genotype", "genotype.csv", "--expression", "traits.csv",
            "--output", "burden.csv", "--analysis", "burden",
            "--variant-sets", "sets.tsv"});
        assertEquals(0, automatic.config().getSetBlockSize());
        assertThrows(IllegalArgumentException.class,
            () -> new QeQTLAnalysisConfig(java.util.Map.of("set_block_size", "-1"))
                .getSetBlockSize());
    }

    @Test
    void parsesSlidingWindowSizeAndStride() throws Exception {
        QeQTLCommandLine.Result explicit = QeQTLCommandLine.parse(new String[] {
            "--genotype", "genotype.csv", "--expression", "traits.csv",
            "--output", "skat.csv", "--analysis", "skat",
            "--window-size", "10000", "--window-stride", "2500"});
        assertEquals(10000, explicit.config().getWindowSize());
        assertEquals(2500, explicit.config().getWindowStride());

        QeQTLCommandLine.Result defaultStride = QeQTLCommandLine.parse(new String[] {
            "--genotype", "genotype.csv", "--expression", "traits.csv",
            "--output", "burden.csv", "--analysis", "burden",
            "--window-size", "5000"});
        assertEquals(5000, defaultStride.config().getWindowStride());
    }
    @Test
    void legacyIniCanBeOverriddenByArguments(@TempDir Path directory) throws Exception {
        Path ini = directory.resolve("analysis.ini");
        Files.writeString(ini, "genotype_file = genotype.csv\n"
            + "expression_file = expression.csv\noutput_file = result.csv\nnum_threads = 2\n");

        QeQTLCommandLine.Result result = QeQTLCommandLine.parse(new String[] {
            "--config", ini.toString(), "--threads", "7", "--genotype-block-rows", "64",
            "--fixed-covariates", "Age,Batch", "--gpu-backend", "cuda", "--precision", "fp32",
			"--residualization", "gpu",
            "--cache-dir", directory.resolve("cache").toString(),
			"--checkpoint-dir", directory.resolve("checkpoint").toString(),
			"--max-trait-patterns", "17",
			"--trait-pattern-scheduler", "genotype",
			"--unestimable-trait-patterns", "skip",
            "--profile-output", directory.resolve("profile.csv").toString(),
            "--rebuild-cache", "--resume", "--keep-checkpoints", "--profile" });
        assertEquals(7, result.config().getNumThreads());
        assertEquals(64, result.config().getGenotypeBlockRows());
        assertArrayEquals(new String[] { "Age", "Batch" }, result.config().getFixedCovariates());
        assertEquals("cuda", result.gpuBackend());
        assertEquals(gov.nih.gpu.GpuPrecision.FP32, result.config().getGpuPrecision());
		assertEquals(QResidualizationMode.GPU, result.config().getResidualizationMode());
        assertTrue(result.config().getGenotypeFilename().startsWith(directory.toString()));
        assertTrue(result.config().getCacheDirectory().startsWith(directory.toString()));
        assertTrue(result.config().getCheckpointDirectory().startsWith(directory.toString()));
        assertTrue(result.config().getRebuildCache());
        assertTrue(result.config().getResume());
        assertTrue(result.config().getKeepCheckpoints());
		assertEquals(17, result.config().getMaximumTraitPatterns());
		assertEquals(QTraitPatternScheduler.GENOTYPE,
			result.config().getTraitPatternScheduler());
		assertEquals(QUnestimableTraitPolicy.SKIP,
			result.config().getUnestimableTraitPolicy());
        assertTrue(result.config().getProfile());
        assertTrue(result.config().getProfileOutputFilename().startsWith(directory.toString()));
    }

    @Test
    void directArgumentsDoNotRequireAnIniFile(@TempDir Path directory) throws Exception {
        QeQTLCommandLine.Result result = QeQTLCommandLine.parse(new String[] {
            "--genotype", directory.resolve("g.csv").toString(),
            "--expression", directory.resolve("e.csv").toString(),
            "--output", directory.resolve("o.csv").toString(),
            "--threshold", "pval", "1e-4", "--validate-only" });
        assertEquals("pval", result.config().getThresholdType());
        assertEquals(1e-4, result.config().getThresholdValue());
        assertEquals("auto", result.config().getGenotypeFileFormat());
        assertTrue(result.config().getValidateOnly());
        assertEquals(0, result.config().getNumThreads());
		assertEquals(QResidualizationMode.AUTO, result.config().getResidualizationMode());
        assertEquals(QeQTLAnalysisConfig.DEFAULT_MINIMUM_MAC,
            result.config().getMinimumMac());
		assertEquals(QeQTLAnalysisConfig.DEFAULT_MAXIMUM_TRAIT_PATTERNS,
			result.config().getMaximumTraitPatterns());
		assertEquals(QTraitPatternScheduler.AUTO,
			result.config().getTraitPatternScheduler());
		assertEquals(QUnestimableTraitPolicy.ERROR,
			result.config().getUnestimableTraitPolicy());
    }

	@Test
	void parsesCohortModelOptions(@TempDir Path directory) throws Exception {
		QeQTLCommandLine.Result result = QeQTLCommandLine.parse(new String[] {
			"--genotype", directory.resolve("g.csv").toString(),
			"--expression", directory.resolve("e.csv").toString(),
			"--covariates", directory.resolve("c.csv").toString(),
			"--cohort-model", directory.resolve("cohorts.tsv").toString(),
			"--cohort-column", "Study", "--output", directory.resolve("o.csv").toString()});
		assertTrue(result.config().getCohortModelFilename().endsWith("cohorts.tsv"));
		assertEquals("Study", result.config().getCohortColumn());
	}

	@Test
	void parsesCacheLifecycleOptions(@TempDir Path directory) throws Exception {
		QeQTLCommandLine.Result result = QeQTLCommandLine.parse(new String[] {
			"--cache-dir", directory.resolve("cache").toString(),
			"--cache-report", directory.resolve("inventory.tsv").toString(),
			"--inspect-cache", "--prune-cache", "--prune-cache-older-than-days", "30",
			"--apply-cache-prune"});
		assertTrue(result.config().getInspectCache());
		assertTrue(result.config().getPruneCache());
		assertTrue(result.config().getApplyCachePrune());
		assertEquals(30, result.config().getCachePruneOlderThanDays());
		assertTrue(result.config().getCacheReportFilename().endsWith("inventory.tsv"));
	}

    @Test
    void preprocessOnlyAndMacDisableAreParsedWithoutAssociationOutput(@TempDir Path directory)
        throws Exception {
        QeQTLCommandLine.Result result = QeQTLCommandLine.parse(new String[] {
            "--genotype", directory.resolve("g.vcf.gz").toString(),
            "--expression", directory.resolve("e.csv").toString(),
            "--genotype-format", "vcf", "--preprocess-only", "--min-mac", "0",
            "--cache-dir", directory.resolve("cache").toString() });
        assertTrue(result.config().getPreprocessOnly());
        assertEquals(0, result.config().getMinimumMac());
        assertEquals(null, result.config().getOutputFilename());
    }

	@Test
	void backendAliasSelectsCpu(@TempDir Path directory) throws Exception {
		QeQTLCommandLine.Result result = QeQTLCommandLine.parse(new String[] {
			"--genotype", directory.resolve("g.csv").toString(),
			"--expression", directory.resolve("e.csv").toString(),
			"--output", directory.resolve("o.csv").toString(),
			"--backend", "cpu", "--printbackendinfo" });
		assertEquals("cpu", result.gpuBackend());
		assertTrue(result.printGpuInfo());
	}

    @Test
    void variantQcArgumentsAreParsed(@TempDir Path directory) throws Exception {
        Path qc = directory.resolve("variants.tsv");
        Path checkpoint = directory.resolve("variant-checkpoint");
        Path index = directory.resolve("g.vcf.gz.tbi");
        Path regions = directory.resolve("regions.tsv");
        QeQTLCommandLine.Result result = QeQTLCommandLine.parse(new String[] {
            "--genotype", directory.resolve("g.vcf.gz").toString(),
            "--expression", directory.resolve("e.csv").toString(),
            "--output", directory.resolve("o.csv").toString(),
            "--genotype-format", "vcf.gz", "--genotype-field", "GT",
            "--genotype-missing", "mean", "--multiallelic", "error",
            "--min-maf", "0.01", "--min-mac", "5", "--variant-qc-output", qc.toString(),
            "--variant-qc-threads", "3", "--variant-qc-checkpoint", checkpoint.toString(),
            "--variant-index", index.toString(), "--region", "geneA=1:100-200",
            "--region", "geneB=2:300-400", "--regions-file", regions.toString(),
            "--region-coordinates", "bed", "--frequency-scope", "pattern" });
        assertEquals("vcf.gz", result.config().getGenotypeFileFormat());
        assertEquals("GT", result.config().getGenotypeField());
        assertEquals("mean", result.config().getGenotypeMissingPolicy());
        assertEquals("error", result.config().getMultiallelicPolicy());
        assertEquals(0.01, result.config().getMinimumMaf());
        assertEquals(5, result.config().getMinimumMac());
        assertEquals(3, result.config().getVariantQcThreads());
        assertEquals(qc.toAbsolutePath().normalize().toString(), result.config().getVariantQcOutputFilename());
        assertEquals(checkpoint.toAbsolutePath().normalize().toString(),
            result.config().getVariantQcCheckpointDirectory());
        assertEquals(index.toAbsolutePath().normalize().toString(),
            result.config().getVariantIndexFilename());
        assertEquals("geneA=1:100-200;geneB=2:300-400", result.config().getRegions());
        assertEquals(regions.toAbsolutePath().normalize().toString(),
            result.config().getRegionsFilename());
        assertEquals("bed", result.config().getRegionCoordinates());
        assertEquals("pattern", result.config().getFrequencyScope());
    }

	@Test
	void explicitMatrixTypesAndMissingnessPoliciesAreParsed(@TempDir Path directory) throws Exception {
		Path qc = directory.resolve("missingness.tsv");
		QeQTLCommandLine.Result result = QeQTLCommandLine.parse(new String[] {
			"--predictor", directory.resolve("methylation.csv").toString(),
			"--traits", directory.resolve("proteomics.csv").toString(),
			"--output", directory.resolve("result.csv").toString(),
			"--predictor-type", "methylation", "--trait-type", "proteomics",
			"--predictor-missing", "mean", "--trait-missing", "pattern",
			"--predictor-flanks", "2", "--covariate-missing", "complete-samples",
			"--sample-alignment", "covariate-subset",
			"--predictor-id-strip-prefix", "P", "--trait-id-strip-prefix", "X",
			"--trait-cache", "memory",
			"--missingness-qc-output", qc.toString(), "--inspect-missingness" });
		assertEquals(QDataType.METHYLATION, result.config().getPredictorDataType());
		assertEquals(QDataType.PROTEOMICS, result.config().getTraitDataType());
		assertEquals(QMissingValuePolicy.MEAN, result.config().getPredictorMissingPolicy());
		assertEquals(QMissingValuePolicy.PATTERN, result.config().getTraitMissingPolicy());
		assertEquals(2, result.config().getPredictorFlankCount());
		assertEquals(gov.nih.eqtl.io.QSampleAlignmentPolicy.COVARIATE_SUBSET,
			result.config().getSampleAlignmentPolicy());
		assertEquals("P", result.config().getGenotypeIdStripPrefix());
		assertEquals("X", result.config().getExpressionIdStripPrefix());
		assertEquals(QTraitCacheMode.MEMORY, result.config().getTraitCacheMode());
		assertTrue(result.config().getInspectMissingness());
		assertEquals(qc.toAbsolutePath().normalize().toString(),
			result.config().getMissingnessQcOutputFilename());
	}

	@Test
	void genericMatrixNamesRequireExplicitBiologicalTypes(@TempDir Path directory) {
		assertThrows(IllegalArgumentException.class, () -> QeQTLCommandLine.parse(new String[] {
			"--predictor", directory.resolve("p.csv").toString(),
			"--expression", directory.resolve("e.csv").toString(),
			"--output", directory.resolve("o.csv").toString() }));
		assertThrows(IllegalArgumentException.class, () -> QeQTLCommandLine.parse(new String[] {
			"--genotype", directory.resolve("g.csv").toString(),
			"--traits", directory.resolve("t.csv").toString(),
			"--output", directory.resolve("o.csv").toString() }));
	}
}
