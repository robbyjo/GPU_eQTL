# GPU eQTL 1.9.4

This release includes [PR #70](https://github.com/robbyjo/GPU_eQTL/pull/70), [PR #71](https://github.com/robbyjo/GPU_eQTL/pull/71), and [PR #72](https://github.com/robbyjo/GPU_eQTL/pull/72): pooled pedigree SKAT, conditional trans signal selection, and cache publication after successful resource close. The new scientific methods are opt-in FP64 paths; existing single-variant, conditional cis and legacy set-test defaults remain unchanged.

## Pooled pedigree SKAT

Use `--analysis skat --mixed-model score --mixed-null-fitter pedigree-block` with increasing `--pooled-skat-maf-cutoffs`, such as `0.002,0.01`. Each trait's exact observed mask uses its fitted pedigree/cohort-residual null. The shared schedule reuses centered dosage patterns, scores and full covariance across neighboring sets, then builds each window/cutoff's weighted kernel and same-law chi-square tail separately. Identical patterns combine squared weights within that window and cutoff while retaining original variant membership in the audit. Aligned observed dosage MAF is computed before trait masking/imputation; cutoff equality is excluded.

`--pooled-skat-schedule direct` is the uncompressed per-window/cutoff comparator. Each schedule needs separate result paths. Tile memory grows with participants times distinct patterns plus squared pattern count; larger tiles may use substantially more memory. This is not a cohort throughput guarantee. See the [pooled SKAT guide](https://github.com/robbyjo/GPU_eQTL/blob/master/docs/POOLED_SKAT.md).

## Conditional trans selection

Use `--conditional-trans` with the pooled pedigree-block model, exact trait positions and an inclusive cis window. The default `--cis-conditioning unique` fixes independently selected cis signals, discovered on demand or imported using `--conditional-cis-results FILE` plus its adjacent audit. `--cis-conditioning all --cis-hit-p P` instead fixes all estimable marginal cis hits, retaining aliases in the audit and using their combined design rank.

The fixed cis span remains in every trans refit, backward check, stopping scan, leave-one-out score and joint GLS estimate. The search includes eligible same-chromosome variants outside the cis boundary and other supplied chromosomes. Supply the complete cis windows and intended competing trans universe together; a chromosome shard limits the search. Completed empty cis sets proceed; requested incomplete or structurally incompatible imports fail. Import checks bind IDs, observed-mask digest, cis candidate count, status and row counts, but cannot prove every upstream model setting. Preserve matching genome build, alleles, transformations, covariates, pedigree and QC. See [conditional trans](https://github.com/robbyjo/GPU_eQTL/blob/master/docs/CONDITIONAL_CIS.md#conditional-trans-signals).

## Cache-close atomicity

A failed source/output close no longer publishes a raw-cache or row-index candidate. Failed rebuilds preserve existing canonical cache/index bytes. Two injected source-close tests independently reproduced both failures against the prior official JAR and pass with the fix. Encoding, CRC checks and signatures are unchanged. This prevents failed candidates from publishing; it does not repair pre-existing corrupt files or establish the cause of external CRC reports.

## Compatibility and validation

New pooled SKAT and conditional trans runs use separate checkpoint identities and require fresh result paths. Compatible exact fitted nulls and aligned raw caches remain reusable when model/input/algebra identities match. Existing omitted-option conditional cis/default marginal identities are retained; explicit option changes remain signature-bound. Earlier pooled/set/BCF migrations and packed-checkpoint rollback rules still apply. Preserve active analysis version pins and checkpoints.

Conditional selection remains adaptive nominal inference and does not supply selection-aware confidence intervals, FDR/FWER control or causal guarantees. Full-cohort throughput/calibration and fresh cross-platform/multi-GPU qualification remain separately scoped. No production deployment or restart is part of this release.

Independent scientific review suites passed 316 tests for each original PR and 323 tests after integration. The final cache-fixed suite contains 325 tests: 320 passed, five optional skips, no failures/errors. Review added cross-feature configuration rejection and a 133-cis-hit batch/rank reference. Dense GLS references cover SKAT and fixed-cis trans models, unequal duplicate weights, exact masks and strict cutoffs. Maven Surefire used Eclipse Adoptium Java 21.0.4 targeting Java 17; exact-JAR probes use Oracle Java 25 separately. Actual RTX 2080 CUDA/OpenCL, native OpenBLAS and portable Java run in qualification. The [public verification receipt](https://robbyjo.github.io/GPU_eQTL/release-1.9.4/verification.json) records the exact artifact, packaged/new-feature/prior-state checks, public hashes and website readback.
