# GPU eQTL v1.9.4.5

Conditional cis and trans scans on CPU can use the existing `--threads N` option to prepare and score rows of the same genotype tile concurrently. This includes small pedigree-block rotations. File reads, native matrix products, selection and tie breaking remain on the calling thread. [PR #87](https://github.com/robbyjo/GPU_eQTL/pull/87)

If a scan is interrupted, the calling thread waits for active row operations to finish before releasing the tile. Short and serial tiles also honor interruption. The benchmark checks the reported worker limit before comparing timings.

## Choosing a worker count

Use `--threads 1` for serial row processing. Larger values use up to the available JVM processor count and the number of independent row chunks in a tile. Small tiles can still run serially. CUDA and OpenCL keep serial host-row processing. The native CPU BLAS setting is independent. [Conditional analysis guide](https://github.com/robbyjo/GPU_eQTL/blob/v1.9.4.5/docs/CONDITIONAL_CIS.md)

The PR benchmark used two native BLAS threads. For 8,176 synthetic trans candidates and 4,608 samples, median full-fit time was 21.00 seconds with one row worker and 17.98 seconds with four. For 3,056 candidates and 768 samples, the medians were 4.84 and 4.98 seconds. Choose a worker count using representative inputs. [Benchmark instructions](https://github.com/robbyjo/GPU_eQTL/blob/v1.9.4.5/benchmarks/README.md#complete-conditional-trans-cpu-timing)

## Upgrade and compatibility

Resume a v1.9.4.4 run with its original options and backend. The checkpoint signature includes an explicitly supplied `--threads` value and the native BLAS thread setting. Use fresh output and checkpoint paths when changing those settings. The fixed-null and refitted covariance policies retain their respective models and output schemas. [Previous upgrade notes](https://github.com/robbyjo/GPU_eQTL/blob/v1.9.4.4/docs/RELEASE_NOTES_1.9.4.4.md#upgrade-and-compatibility)

## Verification

The clean universal build and public JAR each passed 396 of 400 tests, with 4 optional oneMKL cases skipped. Serial, parallel and streaming conditional cis and trans runs matched v1.9.4.4 result and audit files byte for byte on the synthetic compatibility fixtures. [Verification record and asset checksums](https://robbyjo.github.io/GPU_eQTL/release-1.9.4.5/verification.json)
