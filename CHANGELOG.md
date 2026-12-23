# Changelog

## [1.9.4.8](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.4.8) — 2026-12-23

- Speed up pooled conditional scans by grouping adjacent indexed reads and reusing packed buffers within each scan. Existing raw cache files remain compatible.
- Allow `--threads N` to parallelize independent host rows on CUDA as well as CPU. Keep the original thread settings when resuming checkpoints. [Release and upgrade notes](docs/RELEASE_NOTES_1.9.4.8.md)

## [1.9.4.7](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.4.7) — 2026-12-21

- Correct the rank of cancelling burdens in conditional SKAT and restrict local-pattern donors and fallback means to the samples observed for each trait. Use fresh outputs and checkpoints for both affected modes.
- Detect changes to CSV inputs across passes, protect checkpoint files from output collisions and prevent incomplete variant QC exports.
- Reduce partial GPU transfers and verify pooled digests while assembling results. [Release and upgrade notes](docs/RELEASE_NOTES_1.9.4.7.md)

## [1.9.4.6](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.4.6) — 2026-12-14

- Select conditional cis and trans rare-variant SKAT windows under the pooled pedigree model, with a separate selection history for each trait and MAF ceiling.
- Reuse complete rotation tiles that fit the existing cache budget during conditional single-variant scans. [Release and upgrade notes](docs/RELEASE_NOTES_1.9.4.6.md)

## [1.9.4.5](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.4.5) — 2026-12-11

- Allow multiple CPU row workers in conditional cis and trans scans while retaining source-order selection, tie breaking, FP64 calculations, and the existing result and audit schemas.
- Reuse matching v1.9.4.4 checkpoints with their original settings. [Release and upgrade notes](docs/RELEASE_NOTES_1.9.4.5.md)

## [1.9.4.4](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.4.4) — 2026-12-06

- Add `--conditional-covariance fixed-null` to reuse the original pedigree and cohort covariance through pooled conditional cis and trans SNP selection.
- Preserve paired result and audit provenance on resume, count attempted baseline fits, and validate imported fixed-null cis signal evidence against its audit.
- Fixed-null runs need fresh result and checkpoint paths. Omit the new option to resume matching v1.9.4.3 refitted runs. [Upgrade guidance](docs/RELEASE_NOTES_1.9.4.4.md#upgrade-and-compatibility)

## [1.9.4.3](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.4.3) — 2026-12-06

- Add opt-in `--conditional-cycle-search-states 0..1024` for bounded alternative conditioning-set searches, with alias-aware proposals and mandatory full-locus verification.
- Distinguish an exhausted full scan from an estimable P=1 association; preserve finite retained tests, signal caps, exact masks and fixed cis adjustment.
- Omitted-option v1.9.4.2 checkpoints and null identities remain compatible. Enabling/changing the new budget requires fresh result paths. See [upgrade guidance](docs/RELEASE_NOTES_1.9.4.3.md#upgrade-and-compatibility).

## [1.9.4.2](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.4.2) — 2026-12-05

- Reject conditioned responses explained within FP64 projection accuracy. Preserve small contrasts with equivalent intercept encodings and stable joint-effect reporting.
- Add opt-in `--conditional-cycle-restarts 0..64` with retained leave-one-out tests and mandatory full-locus verification; unresolved searches remain explicit.
- Use fresh conditional result/checkpoint paths. Compatible unconditioned null/raw identities remain reusable. See [upgrade guidance](docs/RELEASE_NOTES_1.9.4.2.md#upgrade-and-rerun-guidance).

## [1.9.4.1](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.4.1) — 2026-12-03

- Correct partially missing GT calls, aligned mixed-model predictor ordering, reordered VCF dosage sums, rare-table HWE, empty region inputs and extreme set block sizes.
- Correct full-statistic output and CSV quoting. Protect cache and checkpoint publication, active writers and analysis inputs. Improve portable FP64 matrix products and checkpoint assembly.
- Use the [rerun table](docs/RELEASE_NOTES_1.9.4.1.md#which-associations-to-rerun) to decide which associations, QC reports and downstream analyses to regenerate.

## [1.9.4](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.4) — 2026-12-02

- Publish raw-cache/index candidates only after resource close succeeds; failed builds/rebuilds retain canonical state. Cache bytes and signatures are unchanged.

- Add pooled conditional trans selection with fixed phenotype-specific unique cis signals or all marginal cis hits, completed cis-result import checks, rank-aware alias handling, and separate trans checkpoints. See [conditional trans](docs/CONDITIONAL_CIS.md#conditional-trans-signals).

- Add pooled pedigree SKAT with overlapping-window and nested MAF cutoff reuse, exact duplicate dosage compression, a direct reference schedule, and shared compatible per-trait nulls. See [pooled SKAT](docs/POOLED_SKAT.md).

## [1.9.3.6](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.3.6) — 2026-11-30

- Add opt-in `--conditional-backward final` for a forward pass followed by
  exact backward refinement and a fresh stopping scan after removals. It
  avoids repeated intermediate backward fits when added signals survive.
  The existing every-step procedure remains the default; schedules may select
  different sets and have separate conditional checkpoint identities.

## [1.9.3.5](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.3.5) — 2026-11-30

- Improve memory locality when rotating genotype tiles through small pedigree
  blocks. Each dot product keeps its original arithmetic order; models,
  thresholds, masks and cache/checkpoint identities are unchanged. Add vector
  references for complete/missing masks and mixed block sizes, plus a synthetic
  component benchmark.

## [1.9.3.4](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.3.4) — 2026-11-30

- Add opt-in pooled pedigree-block conditional cis selection with forward
  scans, refitted backward checks, separate conditional and joint estimates,
  bounded genotype reuse and signature-checked per-phenotype resume. Existing
  marginal modes retain their defaults. See the [conditional cis guide](docs/CONDITIONAL_CIS.md).

## [1.9.3.3](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.3.3) — 2026-11-29

- Compact fully committed retained pooled score/audit checkpoint parts into
  checksummed archives after both final outputs publish. A 256-trait pair uses
  six checkpoint files instead of 516, retaining original manifests/digest
  indexes, exact output bytes, legacy resume and interrupted-part evidence.
  Packed checkpoints need a supporting build or restoration of their original
  block entries before rollback; models, thresholds, FP64 arithmetic and raw/null
  cache identities are unchanged.

For release summaries and upgrade instructions, see the website [Updates page](https://robbyjo.github.io/GPU_eQTL/updates.html).

## [1.9.3.2](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.3.2) — 2026-11-28

- Write aligned and rotated FP64 raw-cache rows and CRC32 checksums in bulk, using a reusable row buffer and 1 MiB output buffer. Preserve complete version-1 bytes, canonical NaNs, sample order and atomic publication; existing compatible caches and checkpoints remain reusable.
- Add independent legacy-writer compatibility fixtures and a [reproducible synthetic cache writer benchmark](benchmarks/README.md). Component timings do not establish association throughput or cohort completion time.

## [1.9.3.1](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.3.1) — 2026-11-28

- Prevent concurrent CUDA cold starts from sharing partially extracted JCuda JNI libraries. Initialize the backend bindings once under a lock in a private extraction directory and restore the original temporary-directory property on success or failure.
- Preserve v1.9.3 kernels, precision, models, filters and checkpoint/cache identities. Existing v1.9.3 state remains compatible; earlier upgrade requirements still apply when skipping versions.

## [1.9.3](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.3) — 2026-11-25

- Accelerate window SKAT eigendecomposition with native CPU LAPACK values-only mode, retaining eigenvectors for SKAT-O and the portable FP64 reference. Preserve full score covariance, PSD/rank checks and the selected pedigree spectral REML null.
- Hand expensive positive-gamma series to the existing same-law, error-checked tilted contour inversion after a preferred 2,048-term budget. Keep exact special cases, relative accuracy and explicit failure limits.
- Overlap bounded CPU p-value workers (`--threads`) with subsequent context-owned matrix products, preserving source-ordered atomic result/audit checkpoints. Use fresh set result/checkpoint paths after upgrading; compatible raw caches and null identities are unchanged. See [resource budgeting](docs/SET_TEST_PERFORMANCE.md).

## [1.9.2.8](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.2.8) — 2026-11-24

- Fix pooled REML stalls when a variance component reaches a bound. Project constraint scores before BFGS directions and secant updates, resetting curvature when the free set changes. Keep the model, variance bounds, FP64 precision, total iteration budget and strict `1e-6` projected-score convergence criterion. Numerical nonconvergence remains fatal.
- Use pooled result signature version 7 and shared-null key `pooled-null-v6-projected-bfgs`. Upgrading from v1.9.2.7 or earlier requires fresh pooled result/checkpoint paths and refitted nulls; retain old immutable state. Legacy/set identities and raw/rotated genotype-cache formats are unchanged.

## [1.9.2.7](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.2.7) — 2026-11-23

- Add opt-in `--mixed-trait-batch-size 2..256` for genome-wide pedigree-block score scans with complete predictors. Traits sharing an exact observed mask share one centered/rotated genotype read and batched FP64 score/norm products. Keep per-trait REML fits, variance bounds, strict convergence, explicit residual safeguards and chi-square(1) inference. Default size 1 keeps the previous runner and checkpoint identity; batched results require fresh checkpoints and bind the batch size. Immutable compatible nulls remain reusable.

## [1.9.2.6](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.2.6) — 2026-11-23

- Include both Linux x64 and Windows x64 JCuda/cuBLAS JNI bindings in every build, independent of the build host. Add hardware-independent payload tests and release-JAR checks so a Windows-built universal JAR cannot silently omit its Linux CUDA bindings. The compatible NVIDIA driver and system CUDA/cuBLAS/NVRTC runtime remain separate requirements; numerical code and checkpoint identities are unchanged.

## [1.9.2.5](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.2.5) — 2026-11-23

- Prevent pooled REML line-search stalls near variance boundaries by computing the likelihood change directly from relative covariance and fixed-effect information, instead of subtracting two nearly equal full objectives. Preserve the model, bounds, iteration budget, Armijo allowance and strict `1e-6` projected-score criterion.
- Pooled result signature version 6 and a new shared-null algorithm key require fresh pooled results/checkpoints and refitted nulls when upgrading from v1.9.2.4 or earlier. Preserve earlier immutable state; legacy/set identities and aligned raw-cache formats are unchanged.

## [1.9.2.4](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.2.4) — 2026-11-22

- Stabilize pooled association information at cohort variance boundaries. GPU and scalar products now use the orthonormal weighted design; close subtractions use a reprojected residual norm. This fixes invalid negative information and inaccurate estimates after successful null convergence, preserving the model, fitted null, score law and collinearity threshold.
- Pooled result signature version 5 requires fresh result/checkpoint paths from v1.9.2.3 and earlier. The v4 shared-null key and immutable format are unchanged: the stable score basis is reconstructed from the verified null. Legacy/set signatures and raw-cache formats are unchanged.

## [1.9.2.3](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.2.3) — 2026-11-22

- Stabilize pooled pedigree REML at cohort variance boundaries with weighted Householder QR. Accept score-converged restarts despite objective roundoff and stop zero-length line-search steps. Preserve the statistical model, component bounds, total iteration budget and `1e-6` score criterion.
- Pooled result signature version 4 and a new shared-null key require fresh pooled result/checkpoint paths when upgrading from v1.9.2.2 or earlier. Preserve earlier outputs; legacy/set signatures and aligned raw-cache formats are unchanged.

## [1.9.2.2](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.2.2) — 2026-11-22

- Read explicit BCF header `IDX` values for FILTER/INFO/FORMAT and contigs, including sparse and reordered dictionaries. Reject conflicting or undeclared indices instead of crashing or decoding another field. Native bcftools synthetic fixtures cover GT/DS, sample order, missing calls, non-PASS sites and indexed traversal.
- BCF-derived QC, raw/prepared caches and result checkpoints have a new reader identity. Preserve previous BCF results and use fresh result/checkpoint paths when upgrading; CSV and VCF identities are unchanged.

## [1.9.2.1](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.2.1) — 2026-11-20

- Reuse immutable, checksummed pooled null fits across chromosome processes with `--mixed-null-cache-dir`; per-key process locks avoid duplicate fits. Native weighted-design and large-family products preserve FP64 scalar/dense-R references.
- Verify pooled result/audit parts with model-bound SHA-256 records and checkpoint ownership. Preserve interrupted parts outside cleanup directories and reject lost digest indexes. Proportional inbred-identity reductions retain summed bounds, and deterministic starts share the requested iteration budget.
- Pooled signature version 3 requires fresh result/checkpoint directories when upgrading from v1.9.2. Legacy/spectral signatures and aligned raw-cache formats remain unchanged. See the [release notes](docs/RELEASE_NOTES_1.9.2.1.md) and [pooled guide](docs/POOLED_PEDIGREE_SCORE.md).

## [1.9.2](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.2) — 2026-11-20

- Add opt-in pooled pedigree-block single-variant score analysis: one pedigree cohort, fitted residual variances by cohort, exact observed masks, FP64 score products and optional indexed cis windows.
- Review fixes preserve inference across trait units, reject projected covariance confounding, retain identity variance-sum bounds, reuse the participant pedigree graph, validate exact cis metadata and protect indexed cache reads. See the [release notes](docs/RELEASE_NOTES_1.9.2.md) and [pooled guide](docs/POOLED_PEDIGREE_SCORE.md).
- Pooled draft version-1 checkpoints require fresh result directories. Existing legacy/spectral signatures and aligned raw-cache formats remain unchanged.

## [1.9.1.6](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.1.6) — 2026-11-20

- Resolve extreme SKAT tail accuracy failures for spectra with many weak eigenvalues using a spectrum-aware integration-by-parts remainder bound. Retain every positive eigenvalue, the same weighted chi-square law and SKAT-O inversion, the `2e-11` relative target, work limits and explicit unresolved-case failures. Accepted version-6 checkpoints and aligned raw dosage caches remain compatible under the existing input/model/backend checks.
- Add independent high-precision synthetic tail references down to approximately `2.12e-306`, a closed-form convolution check, scale-invariance tests and extreme-tail quantile inversion. See the [release notes](docs/RELEASE_NOTES_1.9.1.6.md) and [numerical method](docs/SET_TEST_FOUNDATION.md).

## [1.9.1.5](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.1.5) — 2026-11-19

- Stabilize spectral REML profile comparisons and score accumulation across trait units; retain the strict convergence check and use a new spectral checkpoint identity.

## [1.9.1.4](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.1.4) — 2026-11-19

- Add explicit `--set-null-fitter spectral` for continuous pedigree-adjusted set tests. Reuse one bounded exact-mask error-contrast decomposition while fitting each response's original two-component REML objective and preserving genotype score covariance. Include portable/native FP64 references, exact identity handling, actual score diagnostics and signature-incompatible spectral result checkpoints. The default legacy fitter and SKAT tail laws are unchanged. See [spectral set-null documentation](docs/SPECTRAL_SET_NULL.md).

## [1.9.1.3](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.1.3) — 2026-11-17

- Make set-test model-input fingerprints portable across shared-filesystem mounts by signing file contents instead of node-local device/inode keys. Retain local mutation checks and backend/runtime binding. Use fresh set-result checkpoints for the version-6 signature; raw dosage caches remain compatible.

## [1.9.1.2](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.1.2) — 2026-11-17

- Retain pedigree-adjusted set-test traits whose observed pedigree covariance is exactly identity by fitting the identifiable total genetic-plus-residual variance. The combined component is explicit in null diagnostics, and its bounds preserve the original covariance family.
- Bind the new set-null handling to the fitted-model checkpoint signature. Use fresh related-set checkpoints; raw dosage caches remain compatible.

## [1.9.1.1](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.1.1) — 2026-11-16

- Resolve difficult SKAT eigenvalue spectra with a tilted characteristic-function integral when the checked positive-gamma series reaches its work or resolution limit. This evaluates the same distribution, retains explicit error/work checks, and supplies the same tail to SKAT-O quantile inversion.
- Retry recoverable REML null line-search failures in QR/scaled coordinates, preserving the model, variance bounds, convergence tolerances and total iteration budget. Refine likelihood plateaus only with a decreasing projected score and require the original score tolerance. Use the orthonormal design in the fitted projection to reduce cancellation.
- Add independent synthetic Davies/Imhof, closed-form tiny-tail, balanced REML and direct GLS regressions. Version-5 set and version-3 mixed result signatures require fresh checkpoint directories; aligned raw dosage caches remain compatible.
- Repair the renamed upstream JLinAlg artifact URL without changing the pinned library bytes or checksum.

## [1.9.1](https://github.com/robbyjo/GPU_eQTL/releases/tag/v1.9.1) — 2026-11-12

- Added pedigree- and genetic-relationship-adjusted burden, SKAT, and SKAT-O tests, fitting a Gaussian REML null per trait and incorporating its covariance in both genotype scores and score variance.
- Added FP64 CUDA/OpenCL execution for burden aggregation, genotype projection, scores, and score-covariance products, with operation reporting and scalar CPU reference checks.
- Replaced default SKAT-O simulation with joint rho-grid numerical integration, supporting stringent significance thresholds with explicit convergence failures. Correlated-null simulation remains selectable.
- Added exact observed-sample deletion for missing transcript ratios, preserving valid zero/one measurements. Null models, relationship submatrices, genotype filling, and sample-dependent quantities follow each trait's exact sample mask.
- Added independent R/CompQuadForm references, small-tail and hardware comparisons, checkpoint recovery tests, and the [related-set guide](docs/RELATED_SET_TESTS.md).
- Set outputs retain their first 15 columns and append `Sample_mask` and `Null_model`; results are trait-major and audits are per set/trait. Version-4 set checkpoints require a fresh checkpoint directory when upgrading. Raw dosage caches remain compatible.

See the [release notes](docs/RELEASE_NOTES_1.9.1.md) for validation scope and limitations.

## Earlier releases

- [1.9.0.3](docs/RELEASE_NOTES_1.9.0.3.md): unified OpenBLAS GEMM/thread-control binding and clarified requested-thread diagnostics.
- [1.9.0.2](docs/RELEASE_NOTES_1.9.0.2.md): scalar verification of small exact-pattern correlation excursions.
- [1.9.0.1](docs/RELEASE_NOTES_1.9.0.1.md): see the archived release notes.
- [1.9.0](docs/RELEASE_NOTES_1.9.0.md): see the archived release notes.
