# GPU eQTL v1.9.4.3

This release adds optional bounded searches over alternative conditioning sets after a conditional selection cycle. Review of PR #81 also corrected a stopping edge case at `--conditional-p 1` and added fixed-cis CPU/GPU numerical references.

## Bounded conditioning-set search

`--conditional-cycle-search-states 128` enables up to 128 state evaluations after primary selection and any enabled single-variant restarts still report a cycle. The range is 0..1024; the default is zero. Omitted-option behavior is preserved.

The search refines the cycling set and, when it fits the original signal cap, a union of previously admitted variants. It explores alternative significant additions breadth first, deduplicates input/pruned sets and retains a bounded fit cache. A pool of the best 512 significant candidates supplies up to 16 nonalias residualized genotype directions. These limits bound proposals; every original locus variant still participates in the stopping scan.

A result is accepted only when all retained leave-one-out tests are finite and significant and a freshly completed scan of the full original locus finds no further qualifying association. Fixed cis adjustment remains in every conditional-trans fit. Failed optional proposals remain audited; unexpected input/backend errors still stop the analysis. Exhausting the state budget remains an unresolved `selection-cycle`. Signal caps, variance bounds, numerical convergence tolerances, exact masks and nominal thresholds are unchanged.

Recovery remains an adaptive heuristic. It neither guarantees convergence nor supplies selection-adjusted confidence intervals, FDR/FWER control or causal inference. See the [conditional guide](https://github.com/robbyjo/GPU_eQTL/blob/master/docs/CONDITIONAL_CIS.md) and [command-line reference](https://github.com/robbyjo/GPU_eQTL/blob/master/docs/COMMAND_LINE_REFERENCE.md).

## Correct stopping at P=1

Review reproduced a false unresolved result when a full scan had no estimable remaining variants and the allowed entry threshold was P=1. State expansion now records exhaustion explicitly. It distinguishes that valid stop from an estimable association with P exactly one, which still meets the inclusive entry threshold. Nonfinite evidence remains invalid. The enabled state-search identity is version 3; experimental version-2 search checkpoints require fresh paths.

## Upgrade and compatibility

- To resume published v1.9.4.2 marginal or conditional runs, omit the new option and retain the exact original settings. Existing conditional v2 result identities and unconditioned v6/conditioned v7 null identities remain unchanged.
- Enabling the new search or changing its budget requires fresh result/checkpoint paths. Adding an explicit option, including its disabled value `0`, participates in the existing strict configuration digest and can reject a prior checkpoint. Preserve previous results and checkpoints for comparison.
- Compatible raw caches and fitted nulls remain reusable under their full identity checks. Changing only the recovery search does not change a null model's key.
- Earlier correctness migrations still apply: consult the [v1.9.4.2 conditional rerun guidance](https://github.com/robbyjo/GPU_eQTL/blob/v1.9.4.2/docs/RELEASE_NOTES_1.9.4.2.md#upgrade-and-rerun-guidance), the [v1.9.4.1 rerun table](https://github.com/robbyjo/GPU_eQTL/blob/v1.9.4.1/docs/RELEASE_NOTES_1.9.4.1.md#which-associations-to-rerun), and prior set/BCF/packed-checkpoint requirements. Preserve active analysis pins.

Large search budgets can produce long `SelectionTrace` fields. The conditional guide provides a bounded Python CSV-reader example that preserves the complete audit field.

## Verification

Independent review passed 384 tests: 380 passed, four optional oneMKL cases skipped, zero failures/errors, with the external BCF oracle enabled. New fixed-cis state searches on CPU, CUDA and OpenCL recovered the expected two signals at N=96 and N=94, matching fresh scalar models for ranks, effects, standard errors and log10P. Tests also cover aliases, union refinement, budgets/caps, failed proposals, invalid evidence and checkpoint guards. The P=1 regression failed before the review fix.

Maven Surefire ran on Eclipse Adoptium Java 21.0.4 targeting Java 17. Hardware references used Windows RTX 2080 driver 621.47, CUDA/OpenCL, OpenBLAS and Java. The publication receipt records the clean release gate, independent exact-JAR suite, prior-release compatibility and public hashes. Numerical recovery fixtures include seeded cycling states; full-cohort convergence, throughput/calibration and fresh official-JAR cross-platform or concurrent multi-GPU qualification remain separate. No production deployment or active analysis pin change is part of this release.

The clean universal gate and independent exact-JAR suite each passed 384 tests (380 passed, four optional oneMKL skips). All twelve state-search cases also passed with portable Java algebra. Previous-release marginal and four conditional checkpoint/settings combinations retained their bytes, and all three public downloads matched their verified hashes. See the [public verification receipt](https://robbyjo.github.io/GPU_eQTL/release-1.9.4.3/verification.json).
