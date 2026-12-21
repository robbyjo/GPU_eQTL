# Pooled pedigree SKAT

Use `--analysis skat --mixed-model score --mixed-null-fitter pedigree-block` for a continuous phenotype measured across cohorts. The covariance model fits an additive pedigree component in the named pedigree cohort and a residual variance in each cohort. A phenotype and its exact observed sample mask share the same immutable REML null cache entry as the pooled single-variant score analysis when all model and algebra identities match.

For a panel of traits and a genotype region with the intended window memberships, run:

```sh
java -Deqtl.cpu.threads=2 -jar gpu-eqtl.jar \
  --analysis skat --genotype region.bcf --genotype-field GT \
  --min-mac 0 --min-maf 0 --expression traits.csv --covariates covariates.csv \
  --genotype-id-column SampleID --expression-id-column SampleID \
  --fixed-covariates Cohort,Age,PC1 --pedigree pedigree.tsv --pedigree-id-column PedigreeID \
  --mixed-model score --mixed-null-fitter pedigree-block \
  --residual-group-column Cohort --pedigree-group FHS --precision fp64 \
  --window-size 5000 --window-stride 2500 --set-block-size 2 \
  --pooled-skat-maf-cutoffs 0.002,0.01 --set-degenerate skip \
  --predictor-missing mean --trait-missing pattern --threshold pval 0.0001 \
  --mixed-null-cache-dir shared-nulls --cache-dir region-cache \
  --backend cpu --output region-skat.csv
```

Supply the fixed covariates and sample IDs for the study. Supply the original rare-capable genotypes. A previously applied source MAC/MAF filter limits the variants available to every cutoff. Aligned MAF is computed from observed diploid ALT dosages before trait masking or imputation. Specify increasing exclusive ceilings as fractions. The same region can be run with one ceiling. Ploidy-aware frequency definitions for hemizygous samples require a separately supported input and frequency policy. Use the existing set filters only when the analysis requires them.

Sliding windows use the existing one-based coordinate grid. An explicit `--variant-sets` file or indexed VCF/BCF region sets can also define membership. For a marginal scan, every supplied set is crossed with every supplied trait. For a marginal cis panel, select complete windows for the intended trait neighborhood before running. CSV variant IDs must encode `CHROM:POS:REF:ALT`. The set audit records included IDs, counts, estimated variance components and observed cohort sizes for each cutoff, including skipped sets. The statistic is the sum of squared weighted scores in the original trait units. The reporting threshold applies to each cutoff separately.

## Conditional cis and trans windows

Use the same pedigree, cohort, covariate and allele-frequency inputs as pooled SKAT. For example, this command selects 5 kb cis windows for each transcript with a 2.5 kb stride. For VCF/BCF input, `--min-mac 0` allows singletons and doubletons through source QC. The scan below uses the aligned-cohort 1% MAF ceiling.

```sh
java -jar gpu-eqtl.jar --genotype study.bcf --genotype-field GT --min-mac 0 \
  --expression traits.csv --covariates covariates.csv --fixed-covariates Cohort,Age,PC1 \
  --genotype-id-column SampleID --expression-id-column SampleID \
  --pedigree pedigree.tsv --pedigree-id-column PedigreeID \
  --residual-group-column Cohort --pedigree-group FHS \
  --mixed-model score --mixed-null-fitter pedigree-block --analysis skat \
  --window-size 5000 --window-stride 2500 --pooled-skat-maf-cutoffs 0.01 \
  --trait-positions positions.tsv --mixed-cis-window 1000000 \
  --conditional-cis --conditional-p 5e-8 --conditional-max-signals 20 \
  --skat-conditioning svd --predictor-missing mean --trait-missing pattern \
  --set-degenerate skip --output conditional-cis.csv
```

`positions.tsv` has the tab-separated header `ID CHROM POS`, exact trait IDs and one-based positions. Use `--conditional-trans` and a fresh output path for a trans scan. Supply genotypes spanning both the cis neighborhood and the trans regions of interest in the same run. The runner selects cis windows first for that trait and MAF ceiling, then carries their adjustment into the trans search. Specify `--conditional-traits FILE` to limit the scan to exact trait IDs, one per line.

A cis window must fall wholly within the inclusive trait radius. A trans window must be disjoint from that interval. Windows crossing the boundary are recorded in the audit and excluded from both stages. Automatic windows use their actual grid endpoints. Indexed region sets use the normalized declared intervals, including empty intervals. For custom membership TSVs, the span from the first to the last declared position on each chromosome defines the extent.

To test window A given a specified window B, supply the two windows through the grid, indexed regions or a membership TSV. Add `--skat-conditioning-windows condition.tsv` to the conditional scan. For example, the following tab-delimited file places B in one transcript’s null model before testing A:

```text
Trait_ID	Set_ID
transcript.1	B
```

Use exact trait and set IDs, including the full grid window ID for automatic windows. The file can name several windows for a trait and can span chromosomes. Each listed window contributes its retained variants in file order, after subtracting prior contributions, independently for each trait mask and MAF ceiling. A listed window whose variants all belong to earlier windows is audited as an alias. A window with no retained variants after QC or mask filtering makes the requested adjustment unestimable and the analysis fails. Prespecified windows enter the audit and are excluded from the discovery count and the stage signal cap. In trans mode, the cis search also runs with the prespecified adjustment. For the pairwise test alone, supply only the windows of interest and read A’s conditional P value from the candidate audit even if it falls outside the entry threshold.

The target test is regular weighted SKAT for every conditioning mode.

| `--skat-conditioning` | Contribution of selected windows to the null model |
|---|---|
| `svd` | Full numerical rank of the selected dosage columns beyond the ordinary covariates, on the observed trait mask. This represents redundant carrier patterns once. A singleton carried by a different person may still cost one degree of freedom. |
| `burden` | A sample's weighted effect-allele dosage sum for each selected addition enters as a fixed covariate. A positive and a negative variant effect can cancel in this summary. |
| `kernel` | Fit one additional variance component for the weighted genotype kernel of each selected addition, alongside the pedigree and cohort-specific residual terms. |

The null is refitted once for each set of selected windows and reused for every candidate compared at that step. SVD retains singular values above the largest residualized singular value times machine epsilon times the larger matrix dimension. The fit checks whether the augmented fixed design leaves positive residual degrees of freedom. Kernel conditioning fits an additional variance per selected addition using bounded REML and checks its identifiability in the residual contrasts. Larger conditioning sets require additional factorization memory.

In `burden` mode, variants with identical calls and opposite effect alleles can sum to a constant. A constant burden adds no fixed-effect rank. Before normalizing each projected burden, the fit treats its Euclidean norm as zero when it is at most `epsilon × (k + 1) × sum(w_j × ||g_j||)`. Here `epsilon` is FP64 machine epsilon, `k` is the number of added variants, and `g_j` is the centered effect-allele dosage on the trait mask. The same within-window weight scaling applies to the burden and its tolerance.

Use fresh result and checkpoint paths for conditional SKAT with `--skat-conditioning burden` after upgrading from v1.9.4.6. The corrected burden rank check uses execution signature v3. Conditional SKAT with `svd` or `kernel` retains v2. Compatible pooled baseline nulls remain reusable.

For automatic windows the conditional scan builds memberships from the aligned raw cache’s checked row-ID index. The scan reads and checksum-validates dosage rows as needed for scoring. `--conditional-cache-mb` bounds the reusable genotype cache for a trait and MAF ceiling. Zero streams the rows. Sparse cache entries retain a common FP64 dosage and its exceptions. Selected dosages used to refit the null and active scoring tiles require additional memory.

Each forward step compares the candidate windows using only their retained variant IDs outside the union already selected. For windows at bases 1–5,000 and 2,501–7,500, selecting the first means the second contributes only its retained variants at 5,001–7,500. Other variants in that flank may still share carriers with the lead. After selection, a window with no new retained IDs or zero residual genotype rank is recorded as untestable. Initially empty or degenerate sets follow `--set-degenerate error|skip`. In kernel mode a candidate kernel that is indistinguishable from a combination of fitted nuisance covariance components has no conditional P value. A conditional P value measures incremental association in the available samples.

Keep result, audit and QC files outside the conditional checkpoint directory and its sibling recovery directory. The run also owns the adjacent `.owner.lock` file.

The result CSV contains selected windows in entry order. A trans run puts its cis selections in the audit and reports trans windows in the CSV. The accompanying `.sets.tsv` audit records each candidate’s shared and added variant IDs, distinct observed carriers of the added minor alleles, residual target kernel rank, rank added by prior windows to the ordinary fixed-effect design, variance components and stopping status. Equal candidate P values follow definition order. A further qualifying window after `--conditional-max-signals` marks the stage incomplete. An incomplete cis stage blocks trans selection. Each accepted entry reflects its test at the step it entered.

Each MAF ceiling has its own selection history. Use `--conditional-p` for entry and leave the ordinary `--threshold` unset. Nominal P values reflect selection on the same phenotypes. Confirmatory interpretation requires independent replication or calibration of the complete search, including candidate windows, traits and MAF ceilings. Use distinct result and checkpoint paths for each conditioning mode. In kernel mode the score distribution uses the fitted nuisance variances. Finite-sample calibration with sparse carriers and several estimated window variances needs separate validation.

Run the opt-in packaged benchmark with Python 3.10 or newer:

```sh
python benchmarks/conditional-skat.py --jar gpu-eqtl.jar --java java --output-dir conditional-skat-benchmark
```

It runs complete cis-adjusted trans scans on public synthetic genotypes, interleaves the shared cached schedule with the direct uncached schedule, checks every result and audit row, and writes timing medians to `benchmark.json`. Use a new or empty directory for each benchmark.

On the public synthetic fixture (95 observed samples, 325 variants), the shared schedule with the prepared-row cache read 325 rows in six batches. The direct schedule with caching disabled read 1,257 rows in 43 batches. Three interleaved pairs of packaged Windows/OpenBLAS runs had median scan-and-checkpoint times of 0.423 and 0.689 seconds, respectively. Median whole-process times were 2.172 and 2.425 seconds. All runs selected the same trans window after cis adjustment, with matching memberships and statistically equivalent scores and tails within the benchmark tolerances. These measurements describe the fixture and host.

## Shared and direct evaluation

Within each tile of neighboring sets, the default `shared` schedule computes each distinct centered dosage pattern's score and projected cross-products under that trait's null. Each window and ceiling uses its own weighted covariance submatrix and weighted chi-square tail. Identical patterns combine with effective weight `sqrt(sum(w_i^2))` separately for each window and cutoff. The source variant counts and identifiers retain each member. Each trait's sample mask and fitted variance components determine its projection.

`--pooled-skat-schedule direct` recomputes each window and cutoff using all included variant columns, including duplicates. To compare schedules use separate output and checkpoint paths, a shared compatible null cache, identical hardware, and identical thread settings. Match on set, trait and cutoff, including audit-only skipped sets. For timing, collect the printed window-processing time and the full process wall time separately. The former includes indexed tile reads, projection, covariance, eigendecomposition, and P values. The latter also includes input checks, geometry, null loading or fitting, and result publication.

The default tile contains two sets. Larger tiles can reuse more overlapping variants and also form more covariance entries between distinct windows. Peak storage scales with participants times distinct patterns plus the square of the number of distinct patterns in a tile. Group overlapping windows together and benchmark the tile size on representative regions.

Pooled SKAT checkpoints bind the input, set memberships, cutoffs, weights, schedule, model and backend. A changed cutoff or schedule requires a separate result/checkpoint path. The pooled single-variant cache compatibility rules apply to the immutable null fits. Persist the result and its `.sets.tsv` audit together.

Run the public regression suite with `./mvnw -Dtest=QPooledSkatTest test`. It compares the implementation with direct dense generalized least squares on a synthetic pedigree, exercises duplicate patterns with unequal weights, checks an exactly-at-cutoff variant and a missingness mask, and tests the analysis entry point's checkpoint behavior. CUDA and OpenCL comparisons run when those devices are available.
