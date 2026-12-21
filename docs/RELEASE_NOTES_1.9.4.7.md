# GPU eQTL v1.9.4.7

This release corrects two issues that could change association results. Review earlier runs that used conditional SKAT with burden adjustment or local-pattern imputation with missing genotypes and exact trait deletion. Keep the old results and checkpoints for comparison.

## Upgrade and compatibility

- **Conditional SKAT with `--skat-conditioning burden`.** Use fresh result and checkpoint paths. When opposing allele effects cancelled, rounding could turn a constant burden into an extra covariate and reduce residual degrees of freedom by one. The correction covers integer and fractional dosages and preserves the effect-specific treatment of zero-filled missing calls. Burden conditioning uses execution signature v3. SVD and kernel conditioning retain v2. Selection P values remain nominal. [Conditional SKAT guide](https://github.com/robbyjo/GPU_eQTL/blob/v1.9.4.7/docs/POOLED_SKAT.md#conditional-cis-and-trans-windows)
- **Genotype imputation with `--predictor-missing local-pattern`.** Use fresh result and checkpoint paths. Donors and the fallback mean now use only original calls from samples observed for the trait. With missing genotypes and exact trait deletion, choose `--trait-pattern-scheduler pattern` within your configured mask limit. The genotype-outer scheduler rejects this combination, including when selected automatically. Both schedulers still support mean and zero filling. [Missing-value policies](https://github.com/robbyjo/GPU_eQTL/blob/v1.9.4.7/docs/USER_GUIDE.md#matrix-roles-and-missing-values)
- **Variant QC.** If a previous report contained only a header under a locale that uses non-ASCII digits, rerun with the same inputs, settings and QC checkpoint to regenerate the report. Review any downstream use of the incomplete report. The reader accepts earlier localized filenames and checks part order and total record count before replacing the report.
- **Inputs and recovery.** Keep reports outside checkpoint and recovery paths. Review runs where the CSV input changed between passes. The reader checks file identity, size, modification time and row count, so a same-size edit with unchanged metadata can escape detection. Existing compatible raw dosage caches and immutable pooled baseline nulls remain reusable.

## Compute and performance

CUDA and OpenCL transfer only the submitted rectangle of each matrix tile. OpenCL now leaves unused host cells zero after a larger tile. Pooled result assembly checks model-bound digests while copying each part and retains archive integrity checks. The CPU spectral and matrix paths now parse Java engine selection and positive decimal thread counts consistently. FP64 remains the default. FP32 remains an explicit approximate mode.

In synthetic tests on an RTX 2080, the FP64 transfer payload fell from 64 MiB to 10 MiB for a 512 × 512 product in a 2,048 × 2,048 tile. Full-tile times were similar. Assembling 256 pooled parts took 48% less time with packed parts and 24% less with loose parts. All assembled files were byte-identical. These measurements cover specific operations on one host. Whole-cohort performance and independent scientific calibration remain unverified. [Audit, regression evidence and benchmark details](https://github.com/robbyjo/GPU_eQTL/blob/v1.9.4.7/docs/AUDIT_2026-12-21.md)

## Release verification

The clean build and the universal JAR each passed 443 tests. The four optional oneMKL tests skipped in each run passed in the separate oneMKL profile. Public downloads of the JAR, manifest and checksum file matched the verified originals. [Verification record and asset hashes](https://robbyjo.github.io/GPU_eQTL/release-1.9.4.7/verification.json)
