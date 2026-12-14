/*
 * Roby Joehanes
 * 
 * Copyright 2011 Roby Joehanes
 * This file is distributed under the GNU General Public License version 3.0.
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, version 3 of the License.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */
package gov.nih.eqtl;

import gov.nih.eqtl.io.QIniLoader;
import gov.nih.eqtl.io.QSampleAlignmentPolicy;
import gov.nih.eqtl.settest.QSetTestMethod;
import gov.nih.gpu.GpuPrecision;

import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.util.LinkedHashMap;
import java.util.Locale;
import java.util.Map;

/**
 * 
 * @author Roby Joehanes
 *
 */
public class QeQTLAnalysisConfig {
	public static final double DEFAULT_MINIMUM_MAC = 20.0;
	public static final int DEFAULT_MAXIMUM_TRAIT_PATTERNS = 256;

	private Map<String, String> mIni = null;
	
	public QeQTLAnalysisConfig(Map<String, String> ini)
	{	mIni = new LinkedHashMap<String, String>(ini); }

    /** Do not silently run a different statistical model than the one requested. */
    public void requireSupportedAnalysisModel() {
        getSetNullFitter();
        String fitter=getMixedNullFitter();
        boolean block=fitter.equals("pedigree-block");
        int traitBatch=getMixedTraitBatchSize();
        boolean conditional=isConditionalSelection();
        boolean trans=getConditionalTrans();
        if (trans && getConditionalCis())
            throw new IllegalArgumentException("Choose one of --conditional-trans and --conditional-cis");
        if (!trans && (get("cis_conditioning")!=null || get("conditional_cis_results")!=null || get("cis_hit_p")!=null))
            throw new IllegalArgumentException("Cis conditioning options require --conditional-trans");
        if (trans) {
            boolean all=getCisConditioning().equals("all");
            if (all && getConditionalCisResultsFilename()!=null)
                throw new IllegalArgumentException("--conditional-cis-results requires unique cis conditioning");
            if (!all && get("cis_hit_p")!=null)
                throw new IllegalArgumentException("--cis-hit-p requires all cis conditioning");
            getCisHitP();
        }
        if(conditional && (!block || getTraitPositionsFilename()==null || traitBatch!=1 || getGpuPrecision()!=gov.nih.gpu.GpuPrecision.FP64))
            throw new IllegalArgumentException("Conditional selection requires FP64 pedigree-block score, explicit cis positions/window and trait batch 1");
        if(conditional && !getThresholdType().equals("none"))
            throw new IllegalArgumentException("Conditional selection uses --conditional-p; omit --threshold or use --threshold none 0");
        if(!conditional && (get("conditional_p")!=null || get("conditional_max_signals")!=null || get("conditional_cache_mb")!=null || get("conditional_traits")!=null || get("conditional_backward")!=null || get("conditional_cycle_restarts")!=null || get("conditional_covariance")!=null || get("conditional_cycle_search_states")!=null))
            throw new IllegalArgumentException("Conditional settings require --conditional-cis or --conditional-trans");
        getConditionalP();getConditionalMaxSignals();getConditionalCacheBytes();getConditionalBackward();getConditionalCycleRestarts();getConditionalCovariance();getConditionalCycleSearchStates();

        if(traitBatch>1&&(!block||getTraitPositionsFilename()!=null||getPredictorMissingPolicy()!=QMissingValuePolicy.ERROR))
            throw new IllegalArgumentException("mixed-trait-batch-size > 1 requires genome-wide pedigree-block score and predictor-missing error");
        boolean pooledSkat = block && getAnalysisMethod() == QSetTestMethod.SKAT;
        if (pooledSkat) {
            QPooledSkatRunner.cutoffs(this);
            if (traitBatch != 1 || get("set_null_fitter") != null)
                throw new IllegalArgumentException("Pooled SKAT requires trait batch 1 and the pedigree-block fitter");
            if (conditional) {
                requireSupportedSkatSelection();
            } else if (getTraitPositionsFilename() != null || get("mixed_cis_window") != null) {
                throw new IllegalArgumentException("Pooled SKAT trait positions and cis radius require --conditional-cis or --conditional-trans");
            }
            if (!java.util.Set.of("shared", "direct").contains(mIni.getOrDefault("pooled_skat_schedule","shared")))
                throw new IllegalArgumentException("pooled-skat-schedule must be shared or direct");
        } else if (get("pooled_skat_maf_cutoffs") != null || get("pooled_skat_schedule") != null) {
            throw new IllegalArgumentException("Pooled SKAT settings require --analysis skat --mixed-null-fitter pedigree-block");
        }
        if ((get("skat_conditioning") != null || get("skat_conditioning_windows") != null) && !(pooledSkat && conditional))
            throw new IllegalArgumentException("--skat-conditioning and --skat-conditioning-windows require conditional pooled SKAT");
        if(block) {
            if(!getMixedModel().equals("score")||(getAnalysisMethod().isSetTest() && !pooledSkat)||getPedigreeFilename()==null
                ||getRelationshipMatrixFilename()!=null||getRandomCovariates()!=null||getCovariateFilename()==null
                ||get("residual_group_column")==null||get("pedigree_group")==null)
                throw new IllegalArgumentException("pedigree-block requires single-variant or SKAT mixed-model score, pedigree, covariates, residual-group-column and pedigree-group; no GRM or extra random kernels");
            if(!java.util.Set.of(QMissingValuePolicy.ERROR,QMissingValuePolicy.MEAN,QMissingValuePolicy.ZERO).contains(getPredictorMissingPolicy()))
                throw new IllegalArgumentException("pedigree-block predictor missingness must be error, mean or zero");
            if(!getFrequencyScope().equals("aligned"))throw new IllegalArgumentException("pedigree-block currently requires aligned-cohort frequency QC");
            if((get("trait_positions")==null)!=(get("mixed_cis_window")==null))throw new IllegalArgumentException("trait-positions and mixed-cis-window must be specified together");
            if(get("mixed_cis_window")!=null&&Long.parseLong(get("mixed_cis_window"))<0)throw new IllegalArgumentException("Negative cis window");
        } else if(get("residual_group_column")!=null||get("pedigree_group")!=null||get("trait_positions")!=null||get("mixed_cis_window")!=null||get("mixed_null_cache_dir")!=null)
            throw new IllegalArgumentException("Pooled grouping/cis options require mixed-null-fitter pedigree-block");
        if (getAnalysisMethod().isSetTest()) {
            getSkatOMethod(); getSkatORelativeTolerance(); getSkatOMaxEvaluations();
        }
        String mode = getMixedModel();
        if (!java.util.Set.of("none", "score", "reml").contains(mode))
            throw new IllegalArgumentException("--mixed-model must be none, score (GENESIS-style), or reml");
        boolean terms = getRandomCovariates() != null || getPedigreeFilename() != null || getRelationshipMatrixFilename() != null;
        if (getPedigreeFilename() != null && getRelationshipMatrixFilename() != null)
            throw new IllegalArgumentException("Select either --pedigree or --relationship-matrix");
        if (mode.equals("none") && terms)
            throw new IllegalArgumentException("Random/pedigree effects require --mixed-model score or reml");
        if (!mode.equals("none")) {
            if (!terms) throw new IllegalArgumentException("Mixed models require --pedigree, --relationship-matrix, or --random-covariates");
            if (getRandomCovariates() != null && getCovariateFilename() == null)
                throw new IllegalArgumentException("Random-intercept grouping columns require --covariates");
            if (getCohortModelFilename() != null)
                throw new IllegalArgumentException("Fitted mixed models cannot be combined with supplied --cohort-model GLS");
            if (getAnalysisMethod().isSetTest() && mode.equals("reml"))
                throw new IllegalArgumentException("Related set tests use --mixed-model score (one REML null per trait); per-predictor refits do not define a SKAT null");
            if (getGpuPrecision() != GpuPrecision.FP64)
                throw new IllegalArgumentException("Fitted mixed models require FP64");
            if (getDFOffset() != 0 || getThresholdType().equals("rsq") || getRSqOutput() || getSimplifyOutput())
                throw new IllegalArgumentException("Mixed models use explicit score/Wald output; df-offset, rsq, and simplified output are not supported");
            if (getThresholdType().equals("pval") && !(getThresholdValue() > 0 && getThresholdValue() <= 1))
                throw new IllegalArgumentException("Mixed-model p-value threshold must be in (0,1]");
            if (!getGenotypeModel().equals("additive"))
                throw new IllegalArgumentException("Mixed models require the additive predictor model");
            getRemlMaximumIterations();
            if (!java.util.Set.of("residual", "satterthwaite", "kenward-roger").contains(getRemlDf()))
                throw new IllegalArgumentException("Invalid --reml-df");
            if (mode.equals("score") && mIni.containsKey("reml_df"))
                throw new IllegalArgumentException("--reml-df applies only to --mixed-model reml; score tests use chi-square(1)");
        }
        if (mIni.containsKey("pedigree_id_column") && (getPedigreeFilename() == null || getCovariateFilename() == null))
            throw new IllegalArgumentException("--pedigree-id-column requires --pedigree and --covariates");
    }

    private void requireSupportedSkatSelection() {
        getSkatConditioning();
        if (!getCisConditioning().equals("unique") || get("conditional_cis_results") != null || get("cis_hit_p") != null)
            throw new IllegalArgumentException("Conditional trans SKAT selects cis windows from the supplied genotypes; --cis-conditioning all, --conditional-cis-results and --cis-hit-p apply to SNP selection");
        if (!getConditionalCovariance().equals("refit"))
            throw new IllegalArgumentException("Conditional SKAT refits the null model after each selected window");
        for (String option : new String[] {"conditional_backward", "conditional_cycle_restarts", "conditional_cycle_search_states"}) {
            if (get(option) != null)
                throw new IllegalArgumentException("--" + option.replace('_', '-') + " applies to single-variant conditional selection");
        }
    }

    public String getSkatConditioning() {
        String mode = mIni.getOrDefault("skat_conditioning", "svd").toLowerCase(Locale.ROOT);
        if (!java.util.Set.of("svd", "burden", "kernel").contains(mode))
            throw new IllegalArgumentException("--skat-conditioning must be svd, burden or kernel");
        return mode;
    }

    public String getMixedModel() {
        String value = mIni.get("mixed_model");
        if (value == null) return getPedigreeFilename() != null || getRelationshipMatrixFilename() != null || getRandomCovariates() != null ? "score" : "none";
        return value.toLowerCase(Locale.ROOT).equals("genesis") ? "score" : value.toLowerCase(Locale.ROOT);
    }
    public String getMixedNullFitter() {
        String value=mIni.getOrDefault("mixed_null_fitter","legacy").toLowerCase(Locale.ROOT);
        if(!java.util.Set.of("legacy","pedigree-block").contains(value))throw new IllegalArgumentException("mixed-null-fitter must be legacy or pedigree-block");
        return value;
    }
    public boolean getConditionalCis(){String v=mIni.getOrDefault("conditional_cis","false");if(!v.equalsIgnoreCase("true")&&!v.equalsIgnoreCase("false"))throw new IllegalArgumentException("conditional_cis must be true or false");return Boolean.parseBoolean(v);}
    public boolean getConditionalTrans() {
        String value=mIni.getOrDefault("conditional_trans","false");
        if (!value.equalsIgnoreCase("true") && !value.equalsIgnoreCase("false"))
            throw new IllegalArgumentException("conditional_trans must be true or false");
        return Boolean.parseBoolean(value);
    }
    public boolean isConditionalSelection() { return getConditionalTrans() || getConditionalCis(); }
    public String getCisConditioning() {
        String mode=mIni.getOrDefault("cis_conditioning","unique").toLowerCase(Locale.ROOT);
        if (!mode.equals("unique") && !mode.equals("all"))
            throw new IllegalArgumentException("--cis-conditioning must be unique or all");
        return mode;
    }
    public double getCisHitP() {
        if (get("cis_hit_p")==null) return getConditionalP();
        double p=Double.parseDouble(get("cis_hit_p"));
        if (!(p>0 && p<=1)) throw new IllegalArgumentException("--cis-hit-p must be in (0,1]");
        return p;
    }
    public String getConditionalCisResultsFilename() { return expandPath(get("conditional_cis_results"),getIniPath()); }
    public String getConditionalCisAuditFilename() {
        String results=getConditionalCisResultsFilename();
        return results==null?null:results+".conditional.tsv";
    }
    public double getConditionalP(){double v=Double.parseDouble(mIni.getOrDefault("conditional_p","5e-8"));if(!Double.isFinite(v)||v<=0||v>1)throw new IllegalArgumentException("conditional-p must be in (0,1]");return v;}
    public int getConditionalMaxSignals(){int v=Integer.parseInt(mIni.getOrDefault("conditional_max_signals","20"));if(v<1||v>1000)throw new IllegalArgumentException("conditional-max-signals must be 1..1000");return v;}
    public long getConditionalCacheBytes(){long v=Long.parseLong(mIni.getOrDefault("conditional_cache_mb","256"));if(v<0)throw new IllegalArgumentException("conditional-cache-mb must be nonnegative");return Math.multiplyExact(v,1048576L);}
    public String getConditionalTraitsFilename(){return expandPath(get("conditional_traits"),getIniPath());}
    public String getSkatConditioningWindowsFilename() {
        return expandPath(get("skat_conditioning_windows"), getIniPath());
    }
    public String getConditionalBackward(){String v=mIni.getOrDefault("conditional_backward","every-step").toLowerCase(java.util.Locale.ROOT);if(!v.equals("every-step")&&!v.equals("final"))throw new IllegalArgumentException("conditional-backward must be every-step or final");return v;}
    public int getConditionalCycleRestarts(){int v=Integer.parseInt(mIni.getOrDefault("conditional_cycle_restarts","0"));if(v<0||v>64)throw new IllegalArgumentException("conditional-cycle-restarts must be 0..64");return v;}
    public String getConditionalCovariance(){String v=mIni.getOrDefault("conditional_covariance","refit").toLowerCase(java.util.Locale.ROOT);if(!v.equals("refit")&&!v.equals("fixed-null"))throw new IllegalArgumentException("conditional-covariance must be refit or fixed-null");return v;}
    public int getConditionalCycleSearchStates(){int v=Integer.parseInt(mIni.getOrDefault("conditional_cycle_search_states","0"));if(v<0||v>1024)throw new IllegalArgumentException("conditional-cycle-search-states must be 0..1024");return v;}
    public String getTraitPositionsFilename() { return expandPath(get("trait_positions"),getIniPath()); }
    public String getMixedNullCacheDirectory() { return expandPath(get("mixed_null_cache_dir"),getIniPath()); }
    public int getMixedTraitBatchSize() {
        int value=Integer.parseInt(mIni.getOrDefault("mixed_trait_batch_size","1"));
        if(value<1||value>256)throw new IllegalArgumentException("mixed-trait-batch-size must be 1..256");
        return value;
    }
    public String getRemlDf() { return mIni.getOrDefault("reml_df", "residual").toLowerCase(Locale.ROOT); }
    public String getSetNullFitter() {
        String value=mIni.getOrDefault("set_null_fitter","legacy").toLowerCase(Locale.ROOT);
        if(!java.util.Set.of("legacy","spectral").contains(value))throw new IllegalArgumentException("--set-null-fitter must be legacy or spectral");
        if(value.equals("spectral")&&(!getAnalysisMethod().isSetTest()||!getMixedModel().equals("score")
            ||getPedigreeFilename()==null||getRelationshipMatrixFilename()!=null||getRandomCovariates()!=null))
            throw new IllegalArgumentException("--set-null-fitter spectral requires pedigree set tests with --mixed-model score and no additional random kernels");
        return value;
    }
    public String getRelationshipMatrixFilename() { return expandPath(mIni.get("relationship_matrix"), getIniPath()); }
    public String getSkatOMethod() {
        String value = mIni.getOrDefault("skat_o_method", "integration");
        if (!java.util.Set.of("integration", "simulation").contains(value))
            throw new IllegalArgumentException("--skat-o-method must be integration or simulation");
        return value;
    }
    public double getSkatORelativeTolerance() {
        double value = Double.parseDouble(mIni.getOrDefault("skat_o_relative_tolerance", "0.005"));
        if (!(value >= 1e-6 && value <= 0.05))
            throw new IllegalArgumentException("SKAT-O relative tolerance must be between 1e-6 and 0.05");
        return value;
    }
    public int getSkatOMaxEvaluations() {
        int value = Integer.parseInt(mIni.getOrDefault("skat_o_max_evaluations", "1048576"));
        if (value < 256) throw new IllegalArgumentException("SKAT-O maximum evaluations must be at least 256");
        return value;
    }
    public int getRemlMaximumIterations() {
        int value = Integer.parseInt(mIni.getOrDefault("reml_max_iterations", "200"));
        if (value < 1) throw new IllegalArgumentException("--reml-max-iterations must be positive");
        return value;
    }

	private static final String expandPath(String filename, String path)
	{
		if (filename == null)
			return null;
		File f = new File(filename);
		if (!f.isAbsolute())
			filename = (path == null ? "" : path) + filename;
		return filename;
	}

	public String get(String key)
	{ return mIni.get(key); }

	public void set(String key, String value)
	{
		if (value == null)
			mIni.remove(key);
		else
			mIni.put(key, value);
	}

	public Map<String, String> asMap()
	{ return new LinkedHashMap<String, String>(mIni); }

	public String getIniPath()
	{	return mIni.get("ini.path"); } //$NON-NLS-1$

	public String getFamilyFilename()
	{	return expandPath(mIni.get("family_file"), getIniPath()); } //$NON-NLS-1$

	public String getGenotypeFilename()
	{	return expandPath(mIni.get("genotype_file"), getIniPath()); } //$NON-NLS-1$

	public String getExpressionFilename()
	{	return expandPath(mIni.get("expression_file"), getIniPath()); } //$NON-NLS-1$

	public String getCovariateFilename()
	{	return expandPath(mIni.get("covariate_file"), getIniPath()); } //$NON-NLS-1$

	public String getCohortModelFilename()
	{	return expandPath(mIni.get("cohort_model"), getIniPath()); }

	public String getCohortColumn()
	{	return mIni.get("cohort_column"); }

	public String getPedigreeFilename()
	{	return expandPath(mIni.get("pedigree_file"), getIniPath()); } //$NON-NLS-1$

	public String getOutputFilename()
	{	return expandPath(mIni.get("output_file"), getIniPath()); } //$NON-NLS-1$

	public QSetTestMethod getAnalysisMethod()
	{ return QSetTestMethod.parse(mIni.get("analysis")); }

	public String getVariantSetsFilename()
	{ return expandPath(mIni.get("variant_sets"), getIniPath()); }

	public String getSetAuditFilename()
	{ return expandPath(mIni.get("set_audit_output"), getIniPath()); }

	public double getSetMinimumMaf()
	{ return getNonNegativeDouble("set_min_maf"); }

	public double getSetMaximumMaf()
	{
		String value = mIni.get("set_max_maf");
		return value == null ? 0.5 : Double.parseDouble(value);
	}

	public double getSetMinimumMac()
	{ return getNonNegativeDouble("set_min_mac"); }

	public double getSetMaximumMac()
	{
		String value = mIni.get("set_max_mac");
		return value == null ? Double.POSITIVE_INFINITY : Double.parseDouble(value);
	}

	public String getSetAbsentVariantPolicy()
	{ return mIni.get("set_absent_variant"); }

	public String getSetDegeneratePolicy()
	{ return mIni.get("set_degenerate"); }

	public int getSetBlockSize()
	{
		String value = mIni.get("set_block_size");
		if (value == null)
			return 0;
		int parsed = Integer.parseInt(value);
		if (parsed < 0)
			throw new IllegalArgumentException("set_block_size must not be negative");
		return parsed;
	}

	public int getWindowSize()
	{ return getNonNegativeInt("window_size"); }

	public int getWindowStride()
	{
		String value = mIni.get("window_stride");
		return value == null ? getWindowSize() : Integer.parseInt(value);
	}

	public double[] getSkatORhoGrid()
	{
		String value = mIni.get("skat_o_rho_grid");
		if (value == null || value.isBlank()) return new double[] {0, 0.25, 0.5, 0.75, 1};
		String[] fields = value.split(",", -1);
		double[] result = new double[fields.length];
		for (int i = 0; i < fields.length; i++) result[i] = Double.parseDouble(fields[i].trim());
		return result;
	}

	public int getSkatOSimulations()
	{
		String value = mIni.get("skat_o_simulations");
		return value == null ? 10000 : Integer.parseInt(value);
	}

	public long getSkatOSeed()
	{
		String value = mIni.get("skat_o_seed");
		return value == null ? 20260827L : Long.parseLong(value);
	}

	public String[] getLibraryPaths()
	{
		String s = mIni.get("library_path"); //$NON-NLS-1$
		return s == null ? null : s.split(":"); //$NON-NLS-1$
	}

	public String getGenotypeFileFormat()
	{
		String s =  mIni.get("genotype_format");  //$NON-NLS-1$
		return s == null ? "tped" : s.toLowerCase(Locale.ENGLISH);  //$NON-NLS-1$
	}

	public String getExpressionFileFormat()
	{
		String s = mIni.get("expression_format");
		return s == null ? "csv" : s.toLowerCase(Locale.ENGLISH);
	}

	public boolean getGenotypeFileHeader()
	{
		String s =  mIni.get("genotype_file_header");  //$NON-NLS-1$
		return s == null ? true : Boolean.parseBoolean(s);
	}

	public boolean getSimplifyOutput()
	{
		String s =  mIni.get("simplify_output");  //$NON-NLS-1$
		return s == null ? false : Boolean.parseBoolean(s);
	}

	public boolean getRSqOutput()
	{
		String s =  mIni.get("rsq_only");  //$NON-NLS-1$
		return s == null ? false : Boolean.parseBoolean(s);
	}

	public boolean getValidateOnly()
	{
		String s = mIni.get("validate_only");
		return s != null && Boolean.parseBoolean(s);
	}

	public boolean getPreprocessOnly()
	{ return getBoolean("preprocess_only"); }

	public String getGenotypeModel()
	{
		String s =  mIni.get("genotype_model");  //$NON-NLS-1$
		return s == null ? "additive" : s.toLowerCase(Locale.ENGLISH);  //$NON-NLS-1$
	}

	public String getGenotypeField()
	{ return mIni.get("genotype_field"); }

	public String getGenotypeMissingPolicy()
	{
		String value = mIni.get("predictor_missing");
		if (value == null)
			value = mIni.get("genotype_missing");
		return value == null ? "mean" : value;
	}

	public QDataType getPredictorDataType()
	{ return QDataType.parse(mIni.get("predictor_type"), QDataType.GENOTYPE); }

	public QDataType getTraitDataType()
	{ return QDataType.parse(mIni.get("trait_type"), QDataType.EXPRESSION); }

	public QMissingValuePolicy getPredictorMissingPolicy()
	{ return QMissingValuePolicy.parse(getGenotypeMissingPolicy(), QMissingValuePolicy.MEAN); }

	public QMissingValuePolicy getTraitMissingPolicy()
	{ return QMissingValuePolicy.parse(mIni.get("trait_missing"), QMissingValuePolicy.PATTERN); }

	public int getPredictorFlankCount()
	{
		String value = mIni.get("predictor_flanks");
		if (value == null)
			return 1;
		int parsed = Integer.parseInt(value);
		if (parsed < 1)
			throw new IllegalArgumentException("predictor_flanks must be at least 1");
		return parsed;
	}

	public String getCovariateMissingPolicy()
	{
		String value = mIni.get("covariate_missing");
		return value == null ? "complete-samples" : value.trim().toLowerCase(Locale.ROOT).replace('_', '-');
	}

	public boolean getInspectMissingness()
	{ return getBoolean("inspect_missingness"); }

	public String getMissingnessQcOutputFilename()
	{ return expandPath(mIni.get("missingness_qc_output"), getIniPath()); }

	public String getMultiallelicPolicy()
	{ return mIni.get("multiallelic"); }

	public double getMinimumMaf()
	{ return getNonNegativeDouble("min_maf"); }

	public double getMinimumMac()
	{
		String value = mIni.get("min_mac");
		if (value == null)
			return DEFAULT_MINIMUM_MAC;
		double parsed = Double.parseDouble(value);
		if (!Double.isFinite(parsed) || parsed < 0)
			throw new IllegalArgumentException("min_mac must be a finite non-negative number");
		return parsed;
	}

	public String getVariantQcOutputFilename()
	{ return expandPath(mIni.get("variant_qc_output"), getIniPath()); }

	public int getVariantQcThreads()
	{ return getNonNegativeInt("variant_qc_threads"); }

	public String getVariantQcCheckpointDirectory()
	{ return expandPath(mIni.get("variant_qc_checkpoint"), getIniPath()); }

	public String getVariantIndexFilename()
	{ return expandPath(mIni.get("variant_index"), getIniPath()); }

	public String getRegions()
	{ return mIni.get("regions"); }

	public String getRegionsFilename()
	{ return expandPath(mIni.get("regions_file"), getIniPath()); }

	public String getRegionCoordinates()
	{
		String value = mIni.get("region_coordinates");
		return value == null ? "one-based" : value;
	}

	public String getFrequencyScope()
	{
		String value = mIni.get("frequency_scope");
		return value == null ? "aligned" : value.trim().toLowerCase(Locale.ROOT);
	}

	public String[] getFixedCovariates()
	{
		String s = mIni.get("covariate_fixed"); //$NON-NLS-1$
		return s == null ? null : s.split("\\s+"); //$NON-NLS-1$
	}

	public String[] getRandomCovariates()
	{
		String s = mIni.get("covariate_random"); //$NON-NLS-1$
		return s == null ? null : s.split("\\s+"); //$NON-NLS-1$
	}

	public String[] getFactorCovariates()
	{
		String s = mIni.get("covariate_factor"); //$NON-NLS-1$
		return s == null ? null : s.split("\\s+"); //$NON-NLS-1$
	}

	public String getThresholdType()
	{
		String thresholdType = mIni.get("threshold"); //$NON-NLS-1$
		if (thresholdType == null)
			return "none"; //$NON-NLS-1$
		return thresholdType.split("\\s+")[0].trim(); //$NON-NLS-1$
	}

	public double getThresholdValue()
	{
		String thresholdType = mIni.get("threshold"); //$NON-NLS-1$
		if (thresholdType == null)
			return Double.NaN;
		return Double.parseDouble(thresholdType.split("\\s+")[1].trim()); //$NON-NLS-1$
	}

	public int getDFOffset()
	{
		String str = mIni.get("df_offset"); //$NON-NLS-1$
		if (str == null)
			return 0;
		return Integer.parseInt(str);
	}

	public void setDFOffset(int df)
	{
		mIni.put("df_offset", String.valueOf(df)); //$NON-NLS-1$
	}

	public int getBlockSize()
	{
		String str = mIni.get("block_size"); //$NON-NLS-1$
		if (str == null)
			return 0;
		int value = Integer.parseInt(str);
		if (value < 0)
			throw new IllegalArgumentException("block_size must not be negative");
		return value;
	}

	public void setBlockSize(int s)
	{
		mIni.put("block_size", String.valueOf(s)); //$NON-NLS-1$
	}

	public int getNumThreads()
	{
		String str = mIni.get("num_threads"); //$NON-NLS-1$
		if (str == null)
			return 0;
		int value = Integer.parseInt(str);
		if (value < 0)
			throw new IllegalArgumentException("num_threads must not be negative");
		return value;
	}

	public void setNumThreads(int s)
	{
		mIni.put("num_threads", String.valueOf(s)); //$NON-NLS-1$
	}

	public GpuPrecision getGpuPrecision()
	{ return GpuPrecision.parse(mIni.get("precision")); }

	public QResidualizationMode getResidualizationMode()
	{ return QResidualizationMode.parse(mIni.get("residualization")); }

	public int getGenotypeBlockRows()
	{ return getNonNegativeInt("genotype_block_rows"); }

	public int getExpressionBlockRows()
	{ return getNonNegativeInt("expression_block_rows"); }

	public String getGenotypeIdColumn()
	{ return mIni.get("genotype_id_column"); }

	public String getExpressionIdColumn()
	{ return mIni.get("expression_id_column"); }

	public QSampleAlignmentPolicy getSampleAlignmentPolicy()
	{ return QSampleAlignmentPolicy.parse(mIni.get("sample_alignment")); }

	public String getGenotypeIdStripPrefix()
	{
		String value = mIni.get("predictor_id_strip_prefix");
		return value == null ? mIni.get("genotype_id_strip_prefix") : value;
	}

	public String getExpressionIdStripPrefix()
	{
		String value = mIni.get("trait_id_strip_prefix");
		return value == null ? mIni.get("expression_id_strip_prefix") : value;
	}

	public QTraitCacheMode getTraitCacheMode()
	{ return QTraitCacheMode.parse(mIni.get("trait_cache")); }

	public String getCacheDirectory()
	{ return expandPath(mIni.get("cache_dir"), getIniPath()); }

	public boolean getInspectCache()
	{ return getBoolean("inspect_cache"); }

	public boolean getPruneCache()
	{ return getBoolean("prune_cache"); }

	public boolean getApplyCachePrune()
	{ return getBoolean("apply_cache_prune"); }

	public int getCachePruneOlderThanDays()
	{ return getNonNegativeInt("cache_prune_older_than_days"); }

	public String getCacheReportFilename()
	{ return expandPath(mIni.get("cache_report"), getIniPath()); }

	public boolean getRebuildCache()
	{ return getBoolean("rebuild_cache"); }

	public String getCheckpointDirectory()
	{ return expandPath(mIni.get("checkpoint_dir"), getIniPath()); }

	public boolean getResume()
	{ return getBoolean("resume"); }

	public boolean getKeepCheckpoints()
	{ return getBoolean("keep_checkpoints"); }

	public int getMaximumTraitPatterns()
	{
		String value = mIni.get("max_trait_patterns");
		if (value == null)
			return DEFAULT_MAXIMUM_TRAIT_PATTERNS;
		int parsed = Integer.parseInt(value);
		if (parsed < 0)
			throw new IllegalArgumentException("max_trait_patterns must not be negative");
		return parsed;
	}

	public QTraitPatternScheduler getTraitPatternScheduler()
	{ return QTraitPatternScheduler.parse(mIni.get("trait_pattern_scheduler")); }

	public QUnestimableTraitPolicy getUnestimableTraitPolicy()
	{ return QUnestimableTraitPolicy.parse(mIni.get("unestimable_trait_patterns")); }

    public boolean getSkipUnestimableTraits() { return getUnestimableTraitPolicy() == QUnestimableTraitPolicy.SKIP; }

	public boolean getProfile()
	{ return getBoolean("profile") || mIni.get("profile_output") != null; }

	public String getProfileOutputFilename()
	{ return expandPath(mIni.get("profile_output"), getIniPath()); }

	private boolean getBoolean(String key)
	{
		String value = mIni.get(key);
		return value != null && Boolean.parseBoolean(value);
	}

	private int getNonNegativeInt(String key)
	{
		String value = mIni.get(key);
		if (value == null)
			return 0;
		int parsed = Integer.parseInt(value);
		if (parsed < 0)
			throw new IllegalArgumentException(key + " must not be negative");
		return parsed;
	}

	private double getNonNegativeDouble(String key)
	{
		String value = mIni.get(key);
		if (value == null)
			return 0;
		double parsed = Double.parseDouble(value);
		if (!Double.isFinite(parsed) || parsed < 0)
			throw new IllegalArgumentException(key + " must be a finite non-negative number");
		return parsed;
	}

	public static final QeQTLAnalysisConfig loadConfig(String iniFilename) throws IOException
	{
		Map<String, String> ini = null;
		FileReader fr = null;
		if (iniFilename.contains("~"))
			iniFilename = iniFilename.replace("~",System.getProperty("user.home")); //$NON-NLS-1$ //$NON-NLS-2$
		File iniFile = new File(iniFilename).getAbsoluteFile();
		try {
			fr = new FileReader(iniFile);
			ini = QIniLoader.load(fr);
		} finally {
			try {
				if (fr != null) fr.close();
			} catch (Exception e) {}
		}
		String iniPath = iniFile.getParent();
		if (!iniPath.endsWith(File.separator))
			iniPath = iniPath + File.separator;
		ini.put("ini.path", iniPath); //$NON-NLS-1$
		ini.put("ini.file", iniFile.getPath());
		return new QeQTLAnalysisConfig(ini);
	}
}
