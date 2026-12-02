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

Sliding windows use the existing one-based coordinate grid. An explicit `--variant-sets` file or indexed VCF/BCF region sets can also define membership. Every supplied set is crossed with every supplied trait. For cis panels select complete windows for the intended trait neighborhood before running. CSV variant IDs must encode `CHROM:POS:REF:ALT`. The set audit records included IDs, counts, estimated variance components and observed cohort sizes for each cutoff, including skipped sets. The statistic is the sum of squared weighted scores in the original trait units. The reporting threshold applies to each cutoff separately.

## Shared and direct evaluation

Within each tile of neighboring sets, the default `shared` schedule computes each distinct centered dosage pattern's score and projected cross-products under that trait's null. Each window and ceiling uses its own weighted covariance submatrix and weighted chi-square tail. Identical patterns combine with effective weight `sqrt(sum(w_i^2))` separately for each window and cutoff. The source variant counts and identifiers retain each member. Each trait's sample mask and fitted variance components determine its projection.

`--pooled-skat-schedule direct` recomputes each window and cutoff using all included variant columns, including duplicates. To compare schedules use separate output and checkpoint paths, a shared compatible null cache, identical hardware, and identical thread settings. Match on set, trait and cutoff, including audit-only skipped sets. For timing, collect the printed window-processing time and the full process wall time separately. The former includes indexed tile reads, projection, covariance, eigendecomposition, and P values. The latter also includes input checks, geometry, null loading or fitting, and result publication.

The default tile contains two sets. Larger tiles can reuse more overlapping variants and also form more covariance entries between distinct windows. Peak storage scales with participants times distinct patterns plus the square of the number of distinct patterns in a tile. Group overlapping windows together and benchmark the tile size on representative regions.

Pooled SKAT checkpoints bind the input, set memberships, cutoffs, weights, schedule, model and backend. A changed cutoff or schedule requires a separate result/checkpoint path. The pooled single-variant cache compatibility rules apply to the immutable null fits. Persist the result and its `.sets.tsv` audit together.

Run the public regression suite with `./mvnw -Dtest=QPooledSkatTest test`. It compares the implementation with direct dense generalized least squares on a synthetic pedigree, exercises duplicate patterns with unequal weights, checks an exactly-at-cutoff variant and a missingness mask, and tests the analysis entry point's checkpoint behavior. CUDA and OpenCL comparisons run when those devices are available.
