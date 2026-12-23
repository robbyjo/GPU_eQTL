# Conditional cis signals

`--conditional-cis` adds forward selection and backward conditional checks to
the pooled pedigree-block Gaussian score model. It is opt-in, uses FP64 and
keeps the existing default marginal analyses unchanged.

Each selected SNP is conditional on the other selected SNPs for the same
phenotype. This is a statistical signal definition, not a causal-variant claim.

## Selection cycles

Refitted covariance components can make forward/backward selection revisit an
earlier conditioning set. `selection-cycle` is an unresolved result and must
not be treated as converged. The default keeps this explicit failure behavior.

Opt in to bounded alternative searches with `--conditional-cycle-restarts 8`
(0 disables recovery; maximum 64). After a cycle, each restart temporarily
withholds one previously considered variant from the proposal search. Current
cycle survivors are tried first. All model, sample, significance and variant
QC settings remain unchanged. A proposal is accepted only if its retained
leave-one-out tests pass the original cutoff and a new stopping scan across
the **entire original locus**, including the temporarily withheld variant,
finds no additional significant association. Withholding is never a permanent
variant exclusion. Failure to pass the full scan leaves `selection-cycle`.
An unestimable proposal is rejected without reclassifying the original trait;
the remaining restart budget can still find a valid full-locus solution.

The audit trace records each restart and full-locus acceptance or rejection;
fit and scan counts include failed attempts. Forward entry statistics and
selection order for retained variants describe the winning restart. The
algorithm is exploratory adaptive selection and does not guarantee convergence
or selection-adjusted error control. Recovery does not resolve signal caps.
Enabling recovery or changing its budget requires fresh result/checkpoint
paths relative to a run with another budget. The same
rules apply to conditional trans, with every fixed cis covariate preserved.

If single-variant restarts still cycle, `--conditional-cycle-search-states 128`
enables a separate bounded search over alternative conditioning sets (default
0, maximum 1024). It starts at the cycling set and also tries backward refinement
of the union of previously admitted variants when that union fits the original
signal cap. Invalid/rank-deficient seed proposals are rejected. It applies the same backward
tests, and scores every original locus variant. A bounded pool keeps the best
512 significant additions, ordered by conditional score and then SNP ID. Up to
16 distinct residualized genotype directions form the next proposals. Copies
of an equivalent direction, including sign reversal, are deduplicated at the
existing score-collinearity tolerance (`1 - squared_correlation <= 1e-12`).
This only avoids spending proposal branches on aliases; it never filters the
original locus or relaxes the final stopping test.
Breadth-first traversal avoids repeatedly evaluating the same input set or
expanding the same pruned set. Previously scanned pruned sets are marked and
skipped within this one fixed trait/model/locus context; only small set keys
are retained, and acceptance always has a newly completed full scan. Fit/scan
counters record the work actually requested. This can escape an add/remove loop where always
choosing the strongest next variant returns to the same set.

Acceptance requires all retained leave-one-out tests to be finite and
significant and a full original-locus stopping scan with no further significant
association. No variant is permanently excluded and the signal cap is unchanged.
A freshly completed scan with no estimable remaining variants is also a valid
stop, including at `--conditional-p 1`. This is distinguished from an estimable
association with P exactly one, which still meets that inclusive entry threshold.
Failed projection/rank or REML-convergence fits reject only that optional
proposal, with its fit/scan counts retained; primary-search REML failures and
unexpected input/backend errors still fail visibly. Exhausting the state budget
leaves an unresolved `selection-cycle`, not a completed empty result. The audit
marks state attempts, admissions, removals, failed fits and verified acceptance.
Entry statistics/order follow the path to the retained set. This heuristic has
no convergence or post-selection error-control guarantee. Enabling it or
changing its budget requires fresh result/checkpoint paths. Both recovery
options may be combined; single-variant restarts run first.
Resume with the exact original settings: adding an explicit option, even its
disabled value, participates in the existing checkpoint configuration digest.
The enabled search uses a version-3 state-search identity; experimental
version-2 search checkpoints require fresh paths. Omitted-option identities
and both conditioned/unconditioned fitted-null identities remain unchanged.

## Responses explained by conditioning

A conditional response can be completely explained by its fixed covariates and
selected genotypes. Normalizing the remaining FP64 projection roundoff can
otherwise create spurious associations, selection cycles or signal-cap hits.
Conditioned nulls now project twice and reject a residual norm at or below
`gamma_(N+rank) * response_norm`, where `gamma_k = k*eps/(1-k*eps)` and
`eps = Math.ulp(1.0)`. This is a numerical accuracy check, independent of the
response units; it adds no expression-SD or variant filter. When the design
spans an intercept (including full dummy coding), centering before normalization preserves representable
small contrasts in responses with a large offset.
Joint genotype effects also remove an offset before projection when the base
covariates span an intercept. Designs without that base intercept preserve
their origin, including when selected genotypes themselves span a constant.

Such a fit fails explicitly as unestimable. With `--skip-unestimable-traits`,
the audit retains that reason; it is not a completed zero-signal analysis.
The guard also applies to fixed cis adjustment and nested conditional trans.
Conditional cis/trans result identities are now version 2 and conditioned
null-cache keys version 7, including the response-centering context. Equivalent
fixed-effect bases use the same centering decision. Use fresh conditional result/checkpoint paths and
rerun prior conditional analyses that may have reached near-explained designs.
Unconditioned marginal fits and their version-6 null identities are unchanged.

## Run

Use the same genotypes, phenotype transformation, fixed covariates, pedigree,
sample alignment, allele coding, frequency filters and missingness policies as
the marginal analysis. Supply the intended strand-aware TSS for each exact
versioned phenotype ID. No TSS or transcript-version matching is inferred.

```sh
java -Xmx24g -Deqtl.cpu.threads=4 -jar gpu-eqtl.jar \
  --analysis eqtl --backend cuda --precision fp64 \
  --genotype genotypes.bcf --genotype-field GT \
  --expression phenotypes.csv.gz --covariates covariates.csv \
  --genotype-id-column SampleID --expression-id-column SampleID \
  --fixed-covariates Cohort,Age,Sex,PC1,PC2,PCE1,PCE2 \
  --pedigree pedigree.tsv --pedigree-id-column PedigreeID \
  --mixed-model score --mixed-null-fitter pedigree-block \
  --residual-group-column Cohort --pedigree-group FHS \
  --trait-missing pattern --predictor-missing mean \
  --trait-positions phenotype-tss.tsv --mixed-cis-window 1000000 \
  --conditional-cis --conditional-p 5e-8 --conditional-max-signals 20 \
  --conditional-cache-mb 1024 --genotype-block-rows 4096 \
  --mixed-null-cache-dir fitted-nulls --keep-checkpoints \
  --output conditional-signals.csv
```

The PC list and cohort label in this example are placeholders. Supply all
prespecified covariates and the original frequency settings. The mode does not
add HWE, expression-SD, N, N01 or palindromic-allele exclusions. Existing reader
QC still applies. The additive GT or dosage scale and effect allele are inherited
from the predictor source; canonical `CHROM:POS:REF:ALT` IDs make this explicit.

`--conditional-traits FILE` optionally limits selection to exact phenotype IDs,
one per line without a header. Blank, duplicate or absent requested IDs fail.
Other input phenotypes remain visible as `not-requested` audit rows. This can
reuse a marginally significant phenotype list, but excludes phenotypes whose
associations appear only after joint conditioning. Never filter the genotype
candidate input to marginally significant variants: secondary signals can have
weak marginal associations.

`--validate-only` checks the requested-ID list, exact cis metadata and observed-mask
model geometry without fitting nulls or creating conditional checkpoints. For INI
configuration, `conditional_cis` accepts only `true` or `false`.

The mode currently requires `--mixed-model score`,
`--mixed-null-fitter pedigree-block`, explicit paired cis-position/window
arguments, `--mixed-trait-batch-size 1` and FP64. Use `--conditional-p` for
selection; a separate ordinary output `--threshold` is rejected unless `none`.
Single-variant selection uses the pooled pedigree covariance and additive SNP dosage model.
For regional conditional scans with SVD, burden or kernel adjustment, select
`--analysis skat`. See [conditional pooled SKAT](POOLED_SKAT.md#conditional-cis-and-trans-windows).

## Procedure

1. Fit the original null and scan the entire eligible cis window.
2. Add the lowest conditional P-value variant if it passes `--conditional-p`
   (default `5e-8`). Exact log-P ties use lexical variant ID order.
3. Check every selected SNP against a reduced model containing the other
   selected SNPs. Re-estimate REML variance components for each distinct
   conditioning set; remove the weakest failing SNP and repeat.
4. Continue adding and checking until no remaining SNP qualifies. Final
   leave-one-out score tests and joint GLS estimates are reported separately.

The selected-set null is fitted once and scores every candidate SNP. REML is
not repeated for each scanned candidate. Small sets are checked directly with
refitted score tests, avoiding a separate approximate Wald screening stage.
Within a phenotype, recent selected-set fits are retained in a bounded cache;
compatible immutable fitted nulls are also reusable from disk.

For fewer intermediate null fits, opt into `--conditional-backward final`
(`conditional_backward = final` in INI). It first adds qualifying variants
without backward refits between additions, then removes failing selected
variants using the same exact reduced-model tests. Any removal triggers a new
forward scan, so completion still requires both a stable retained set and no
qualifying remaining candidate. It also refines a set before declaring a cap.
The audit trace marks `phase:backward`; `NullFitsRequested` counts requests after
bounded in-memory reuse, including requests served by the disk null cache.
Evicted conditioning sets can be requested again. When all added variants survive, the number of fitted
conditioning sets grows linearly rather than quadratically with signal count.

Omitting `--conditional-backward` retains the original `every-step` procedure.
Within the corrected conditional identity, keep the option omitted when resuming:
adding even an explicit default changes the signed configuration. The schedules can follow different selection paths
and select different variants; final refinement is an explicit method choice,
not a numerically equivalent shortcut. It has a separate result identity and
cannot resume an every-step checkpoint. Compatible raw and exact fitted-null
caches remain reusable. Compare schedules using fresh outputs and retain the
chosen schedule in analysis provenance. Both use adaptive nominal inference;
neither schedule by itself calibrates post-selection error rates.

Exact observed phenotype masks, trait-mask genotype filling, cohort residual
variances, pedigree relationships and strict convergence remain in force.
Conditioning designs share the same mask's pedigree eigensystem and rebuild
the exact fixed-effect QR. Rank-deficient conditioning fails visibly; candidate
score information identifies duplicate or degenerate variants without imposing
an LD-pruning cutoff.

The safety cap defaults to 20. If another candidate qualifies at that cap,
the phenotype is `limit-reached`, not complete. Repeated selected sets produce
`selection-cycle`. Numerical REML failures remain fatal. Explicitly allowed
unestimable traits appear in the audit. Such outcomes are not accepted as
completed independent-signal sets.

## Outputs and resume

- The requested CSV contains one row per selected variant. `Effect`, `SE`,
  `Statistic` and `log10P` are the final leave-one-out conditional score result.
  `ForwardLog10P` and `SelectionOrder` describe admission. `JointEffect`,
  `JointSE` and `JointWaldLog10P` are GLS estimates from the final joint model.
  `ConditioningVariants` lists the other selected IDs; the exact ordered sample
  mask has a SHA-256 identity. Variance components, rank and convergence fields
  belong to the row's reduced conditional null.
- `<output>.conditional.tsv` preserves every phenotype's status, cohort counts,
  cis candidate count, selected count, final remaining minimum log-P, requested
  fit count, full scan count, selection trace and sample-mask identity. A
  remaining value of zero means no eligible nondegenerate unselected candidate
  was found; it is not an exported association at P=1.
- `<output>.conditional-checkpoint` uses a distinct conditional algorithm
  signature, paired result/audit parts, digest verification, ownership locks
  and the existing completed-part archive support. `--resume` reuses only
  compatible committed phenotypes. An interrupted phenotype can reuse its
  immutable fitted nulls but repeats its selection scans. Uncommitted parts
  remain outside cleaned checkpoint directories. New result paths are required
  when changing selection thresholds, input files, requested traits or backend
  identity.

Large cycle-search budgets can produce long `SelectionTrace` fields. Preserve
the complete trace when reading the TSV. For Python's standard CSV reader,
set an explicit bounded field limit before parsing:

```python
import csv

csv.field_size_limit(64 * 1024 * 1024)
with open("conditional-signals.csv.conditional.tsv", newline="") as stream:
    audits = list(csv.DictReader(stream, delimiter="\t"))
```

`--conditional-cache-mb` limits the FP64 genotype rotations retained per phenotype.
The effective budget is also bounded by one quarter of the JVM heap. The limit
counts retained FP64 values. Java array headers, references and temporary working
tiles require additional heap. If a full
cis or trans locus exceeds that budget, the runner retains as many whole scan
tiles as fit, in input order. It streams the remainder on each selection pass.
Zero streams the entire locus. Partial caching recomputes individual selected
rows using their original multiplication shape. With `--profile`, each completed
trait reports retained and eligible row counts, the effective payload limit and
the number of full-width tile requests served from this cache. Tiled computation avoids a dense
sample projector and a full variant-by-variant LD matrix. Runtime depends on cis size, masks, conditioning
rounds, REML convergence and cache residency. Benchmark representative inputs
before extrapolating throughput.

For CPU and CUDA conditional scans, `--threads N` distributes the host work for each
genotype tile across at most N workers. Each worker prepares and scores independent
rows. The calling thread owns the CUDA context. OpenCL keeps serial row
processing. The order of file reads, native matrix products and variant selection
stays the same. Each variant uses the same FP64 operations and sample order. Omitted, zero or one selects serial row processing.
The reported row-worker limit applies to a full genotype tile and is capped by
the processors available to the JVM. Small tiles can run with fewer workers.
Keep the original thread option when resuming a checkpoint, because the
configuration signature includes explicitly supplied thread counts. Budget
native BLAS and Java workers with the other fits on the same host.
Benchmark representative workloads before increasing production concurrency.

## Fixed null covariance (opt-in)

`--conditional-covariance refit|fixed-null` defaults to `refit`, preserving
the existing conditional model, output schema and checkpoint identity. With
`fixed-null`, estimate the full variance-component vector once per phenotype
and exact observed-sample mask under the original covariate-only model. Hold
both pedigree and cohort residual components fixed throughout forward and
backward selection, all leave-one-out tests, the full-locus stopping scan and
joint GLS reporting. The SNP and covariate coefficients are still refitted by
GLS. The response scale is also held fixed; conditional residuals are never
renormalized to estimate a new variance. For example, add:

```sh
--conditional-covariance fixed-null --conditional-backward final
```

This avoids repeated REML optimization and covariance-update feedback. It is
a variance-reuse approximation: a strong cis effect can inflate the original
null variance, changing standard errors, P-values and power relative to
conditional covariance refitting. It does not guarantee stepwise convergence,
remove signal caps or calibrate adaptive inference. Completed sets still need
significant leave-one-out tests and an insignificant full original-locus scan.
Unresolved cycles, caps, baseline covariance nonconvergence and rank failures
remain explicit. The original null uses the FP64 projection/centering guard;
an original covariate-explained response is unestimable. A response explained
only after adding SNPs has a valid GLS mean fit under the positive fixed
covariance, without normalizing its projection roundoff.

Fixed-null results require fresh result/checkpoint paths. Only the original
guarded covariate-only REML fit enters the immutable shared-null cache;
conditional GLS fits never enter that cache. Unconditioned marginal fitting
and its v6 keys are unchanged. Reusing a compatible baseline null performs
zero new covariance optimizations. Genotype tile caching/streaming and both
backward schedules remain available.

Fixed-null CSVs add `fixed-null` to the test name and append
`CovariancePolicy`, `CovarianceFitRank`, `CovarianceFitREMLLogLik`,
`CovarianceFitMaxProjectedScore`, `CovarianceFitIterations`,
`CovarianceFitReused`, `CovarianceFitsRequested` and `CovarianceFitsExecuted`.
These fields describe the original null covariance fit. Per-row `Iterations`
is zero and `MaxProjectedScore` is NaN because no conditional covariance
optimization is attempted. `REMLLogLik` evaluates the restricted likelihood
at the held covariance; it is not a maximized conditional REML likelihood.
The audit renames `NullFitsRequested` to `GLSFitsRequested` and appends the same
covariance fields. GLS counts include distinct mean-fit cache misses, including
the empty selected set. A trait skipped before a covariance request has zero
requests and executions. If the baseline fitting routine is called and rejects
the response as unestimable, the audit records one request and one execution.
Convergence and cache-reuse fields are unavailable for that failed fit.

The fixed-null checkpoint commits the signed trait audit before its signal rows.
If that write pair is interrupted, the audit supplies the original fit provenance
when the signal rows are recovered. Use fresh result and checkpoint paths for
the version-2 fixed-null format when upgrading from experimental PR builds.
Audit fit/scan totals for conditional trans still cover the trans selection;
any on-demand cis selection uses the same baseline covariance.

For conditional trans, estimate covariance **before** adding fixed cis hits,
whether hits are imported, selected on demand or supplied by `all` mode. The
original covariance is held through cis and trans mean fits. The import reader
requires a matching covariance-policy schema and checks identifiers, masks,
counts and completion. It cannot establish full upstream model equivalence.
Preserve the cis analysis protocol and software provenance.

The general variance-reuse tradeoff is discussed by
[EMMAX (Kang et al., 2010)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3092069/)
and [GEMMA (Zhou and Stephens, 2012)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3386377/).
These references do not validate this particular pooled stepwise procedure.

## Adaptive inference

The default cutoff is nominal. Adaptive selection does not establish FDR/FWER
control or valid post-selection confidence intervals. Prespecify testing
families and use an appropriate model-aware calibration procedure for
confirmatory claims. Freely permuting related samples is inappropriate.
Counts across correlated isoforms are not counts of distinct causal loci.

## Conditional trans signals

Use the pooled FP64 pedigree-block model and trait positions from the cis run.
Supply genotypes covering each complete cis window and the intended trans search
universe. For each trait, trans includes eligible same-chromosome variants
outside the inclusive cis window and eligible variants on other chromosomes.
The genotype input determines the scope. A trans-only chromosome shard can
omit cis covariates or competing trans signals.

To reuse a finished conditional cis analysis, add these options to the model
arguments in the example above, replacing the cis flag and output path:

```sh
--conditional-trans --conditional-cis-results conditional-signals.csv \
  --output conditional-trans.csv
```

The default cis conditioning mode is `unique`. Supply the original result CSV
with its adjacent `.conditional.tsv` audit. Each requested phenotype needs
a completed cis audit, including phenotypes with zero surviving cis signals.
The reader checks the exact phenotype and SNP IDs, observed sample-mask digest,
eligible cis count, final selection status and result count. Fixed-null signal
rows must also match their audit on all eight original covariance-fit fields. Use the same
genome build, allele coding, phenotype transformation, genotype QC, covariates
and pedigree as the cis analysis. The cis CSV and audit do not record every
upstream model setting. Omitting the CSV computes conditional cis selection
for each trait with the specified selection settings before its trans scan.

To condition on every marginal cis hit, use:

```sh
--conditional-trans --cis-conditioning all --cis-hit-p 5e-8 \
  --output conditional-trans-all-cis.csv
```

This scores the full eligible cis window under the unconditioned pooled null.
Every estimable cis SNP at or below `--cis-hit-p` enters the fixed adjustment.
The default cis hit threshold equals `--conditional-p`. The model uses the
rank of the combined fixed-effect design on the observed trait mask. Redundant
cis genotypes remain listed in the audit and contribute their shared column
space once. A saturated or otherwise unestimable design follows the existing
unestimable-trait policy.

Both modes keep the cis adjustment throughout trans forward selection, backward
removal, the stopping scan, the final leave-one-out score tests and joint GLS.
The trans signal cap applies only to selected trans SNPs. A completed empty cis
set fits the original nuisance design and proceeds to trans selection.
`--conditional-backward every-step|final`, `--conditional-traits`, and streaming
or cached genotype tiles work as in conditional cis. Each phenotype searches
all eligible trans variants each round, including those with weak marginal
associations. Across-chromosome selection requires competing chromosomes in
the same run.

The CSV contains surviving trans SNPs. `ConditioningVariants` lists all fixed
cis hits followed by the other retained trans SNPs. The audit reports the trans
candidate count, cis mode, cis hit count, added cis rank and exact fixed cis IDs.
Its fit and scan counts cover trans selection. Use a distinct output and
checkpoint path for each run. Both imported cis files participate in the result
signature. `--validate-only` checks imported cis records against the trait mask
and window. On-demand signal discovery and conditioning-rank checks run during
the analysis. The same adaptive nominal inference caveats apply.
