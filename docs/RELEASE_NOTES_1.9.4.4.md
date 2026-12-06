# GPU eQTL v1.9.4.4

Pooled conditional cis and trans analyses can now estimate pedigree and cohort residual variances once per phenotype, then use that covariance throughout SNP selection. The default continues to refit variance components as the conditioning set changes. [PR #84](https://github.com/robbyjo/GPU_eQTL/pull/84)

## Using fixed-null covariance

Add `--conditional-covariance fixed-null` to a conditional pedigree-block score command. The original covariate-only fit uses the phenotype’s exact observed samples. In a trans analysis this fit takes place before adding any cis SNPs. Each forward, backward, or cycle-recovery step uses generalized least squares (GLS) to update the mean model while holding the variance components and response scale fixed. Leave-one-out tests, the final scan of the original locus, and joint estimates all use this covariance. [Conditional analysis guide](https://github.com/robbyjo/GPU_eQTL/blob/master/docs/CONDITIONAL_CIS.md#fixed-null-covariance-opt-in)

A strong SNP effect can contribute to the variance estimated under the original null. As a result, standard errors, P-values and selected signals can differ from the default `refit` analysis. The entry and retention thresholds are nominal. Selection can still reach its signal cap or end in an unresolved cycle.

## Results and audit

The fixed-null output identifies the covariance policy and the rank, restricted log-likelihood, and convergence of the original fit. It distinguishes reuse of a cached fit from a covariance optimization. For a conditional mean fit, `REMLLogLik` evaluates the model at the held covariance, `Iterations` is zero, and `MaxProjectedScore` is NaN.

An interrupted trait resumes with consistent covariance evidence across its result and audit. The audit distinguishes an attempted but unestimable original fit from a trait skipped before fitting. When importing fixed-null cis hits for trans, the reader checks each signal’s reported covariance evidence against its trait audit. Use the result and audit from the same cis analysis.

The fixed-GLS score calculation reuses its weighted QR basis, avoiding an extra matrix of eight bytes per observed sample per mean-model column for each fit.

## Upgrade and compatibility

- To resume a v1.9.4.3 run, retain its original options and omit `--conditional-covariance`. The checkpoint signature includes explicitly supplied options, including `refit`.
- Use fresh output and checkpoint paths for `fixed-null`. Preserve experimental fixed-null checkpoints and start new result paths when moving to this release. For a fixed-null trans run with imported cis hits, generate the cis results and audit using the matching fixed-null policy.
- The fixed-null option stores only the original covariate-only REML fit in the shared-null cache. A fit can be reused when the full guarded model, sample mask, response, and numerical engine match. Conditional GLS fits are computed in memory. Existing raw caches and marginal or refitted nulls retain their usual signature checks.
- Upgrades from older versions also follow the earlier conditional checkpoint guidance. [v1.9.4.3 upgrade notes](https://github.com/robbyjo/GPU_eQTL/blob/v1.9.4.3/docs/RELEASE_NOTES_1.9.4.3.md#upgrade-and-compatibility)

## Verification

The clean universal build and the published JAR both passed 392 of 396 tests, with 4 optional oneMKL cases skipped. CPU, CUDA and OpenCL fixed-covariance score tests passed. An independent dense GLS calculation in R matched the packaged results on synthetic traits with 96 and 94 observed samples. [Verification record and public asset checksums](https://robbyjo.github.io/GPU_eQTL/release-1.9.4.4/verification.json)
