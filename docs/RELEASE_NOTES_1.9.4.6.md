# GPU eQTL v1.9.4.6

Pooled pedigree analyses can now select rare-variant windows with regular FP64 SKAT. Combine `--analysis skat` with `--conditional-cis` or `--conditional-trans`. Each trait and MAF ceiling has its own selection history. A trans scan first completes cis conditioning. Choose `--skat-conditioning svd|burden|kernel` for dosage-basis, weighted-burden, or random-kernel conditioning. Selection P values are nominal. [Methods and worked example](https://github.com/robbyjo/GPU_eQTL/blob/v1.9.4.6/docs/POOLED_SKAT.md#conditional-cis-and-trans-windows) · [PR #91](https://github.com/robbyjo/GPU_eQTL/pull/91)

Conditional single-variant cis and trans scans now reuse complete rotation tiles that fit within `--conditional-cache-mb`. The remaining tiles stream in source order. Set the cache budget to zero for streaming throughout the scan. [Conditional single-variant guide](https://github.com/robbyjo/GPU_eQTL/blob/v1.9.4.6/docs/CONDITIONAL_CIS.md) · [PR #90](https://github.com/robbyjo/GPU_eQTL/pull/90)

## Upgrade and compatibility

Use fresh result and checkpoint paths for the new conditional SKAT analysis, including runs made with the draft PR. This release corrects the rank calculation for independently scaled burden covariates and repeated dosage columns. Keep the original options, inputs and backend when resuming a compatible v1.9.4.5 conditional single-variant analysis. Existing immutable baseline nulls remain reusable under their original signatures.

## Verification

The clean build and the public JAR each passed 421 tests, with 4 optional oneMKL cases skipped. All four prior-release single-variant checkpoint fixtures resumed. The conditional SKAT benchmark compared every result and audit row across direct and shared scans. [Full verification record](https://robbyjo.github.io/GPU_eQTL/release-1.9.4.6/verification.json)
