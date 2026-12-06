# GPU eQTL v1.9.4.2

This patch corrects numerical handling of conditioned responses and adds optional, bounded recovery from conditional selection cycles. PR #78 also received independent fixes for equivalent intercept encodings and joint-effect reporting with a large response offset.

## Conditional projection accuracy

A response fully explained by fixed covariates and conditioning genotypes must not produce associations from normalized FP64 projection roundoff. Conditioned fits now reproject and reject residual norms within a scale-free FP64 accumulation bound. Such a fit is explicitly unestimable; `--skip-unestimable-traits` retains the reason in the audit instead of treating it as a completed zero-signal result.

When the fixed-effect space spans an intercept, centering before normalization preserves small representable response contrasts. This includes an intercept represented by full dummy coding. Equivalent fixed-effect bases make the same centering and cache decisions. Joint genotype effects remove an offset before rotation only when the base covariates span an intercept; no-intercept designs retain their origin.

## Optional cycle recovery

Use `--conditional-cycle-restarts 8` to allow up to eight alternative searches after a selection cycle. The range is 0..64 and the default is zero. Each proposal temporarily withholds one previously considered variant. Acceptance requires significant retained leave-one-out tests and a fresh stopping scan across the **entire original locus**, including the withheld variant. Failed and unestimable proposals remain audited. Fixed cis adjustment is retained in conditional trans analyses.

Exhausting the budget leaves an unresolved `selection-cycle`. Recovery neither raises signal caps nor guarantees convergence. Conditional inference remains adaptive nominal inference, without selection-adjusted confidence intervals, FDR/FWER control or causal guarantees. See the [conditional guide](https://github.com/robbyjo/GPU_eQTL/blob/master/docs/CONDITIONAL_CIS.md).

## Upgrade and rerun guidance

- **All conditional cis/trans checkpoint paths:** use fresh result/checkpoint paths. Conditional result identities change to v2 and conditioned fitted-null keys to v7. Preserve previous results and checkpoints for comparison. Changing the restart budget also requires separate result paths.
- **Prior conditional analyses with nearly explained designs, selection cycles, signal-cap hits or large response offsets:** rerun with the corrected build and inspect the explicit completion/unestimable status. Regenerate affected cis results before using them as imported cis inputs for conditional trans. Structural import validation cannot establish complete upstream provenance.
- **Unconditioned marginal analyses:** this patch preserves their fitting behavior and version-6 null identities. Compatible raw caches and unconditioned fitted nulls remain reusable when their full identities match. This patch alone does not require rerunning those associations.
- **Earlier correctness migrations:** the [v1.9.4.1 rerun table](https://github.com/robbyjo/GPU_eQTL/blob/v1.9.4.1/docs/RELEASE_NOTES_1.9.4.1.md#which-associations-to-rerun), earlier set/BCF migrations and packed-checkpoint rollback requirements still apply. Preserve active analysis version pins.

## Verification

Independent review reproduced the remaining implicit-intercept failure and large-offset joint-effect error before correction. The corrected review suite passed 372 tests: 368 passed, four optional oneMKL cases skipped, zero failures/errors, including the external BCF oracle. References cover explained responses, genuine small residuals, scaling, exact masks, intercept translations, equivalent bases, no-intercept scalar GLS, cis/trans adjustment, restart acceptance/rejection, auditing and checkpoint guards.

Maven Surefire ran on Eclipse Adoptium Java 21.0.4 targeting Java 17. Windows RTX 2080 driver 621.47 exercised CUDA/OpenCL, with OpenBLAS and portable Java references. The release verification receipt records the clean artifact gate, exact-JAR runtime, public asset hashes and website checks after publication. Full-cohort throughput/calibration and fresh cross-platform or concurrent multi-GPU qualification remain separate. No production deployment or active analysis pin change is part of this release.

The clean universal gate and exact-JAR suite each passed 372 tests (368 passed, four optional oneMKL skips). All six portable-Java projection checks and previous-release compatibility checks passed. All three public downloads matched their verified bytes. See the [public verification receipt](https://robbyjo.github.io/GPU_eQTL/release-1.9.4.2/verification.json).
