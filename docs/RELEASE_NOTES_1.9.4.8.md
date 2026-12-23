# GPU eQTL v1.9.4.8

Pooled conditional cis and trans scans now read adjacent genotype rows together and reuse packed buffers within each scan. Every indexed read still checks the row identity and full-row checksum. Each new fit gets fresh buffers.

## Upgrade and thread settings

- **Resuming a checkpoint.** Keep the original command settings, including `--threads`. If you omitted the option, leave it out when resuming. Explicit thread counts are part of the checkpoint signature. Use separate output and checkpoint paths to try a different setting.
- **Starting a scan.** On CPU and CUDA, `--threads 4` lets up to four workers prepare and score independent rows on the host. The calling thread retains exclusive use of the CUDA context. Omitting the option or setting it to zero or one keeps row processing serial. OpenCL continues to process these rows serially. Allow for native BLAS threads when choosing a worker count.
- **Existing data.** Compatible raw dosage caches remain reusable. The FP64 default, sample order and variant selection order are unchanged. If upgrading from before v1.9.4.7, also review the [earlier checkpoint guidance for conditional SKAT and local-pattern imputation](https://github.com/robbyjo/GPU_eQTL/blob/v1.9.4.7/docs/RELEASE_NOTES_1.9.4.7.md#upgrade-and-compatibility).

## What the benchmarks showed

On synthetic datasets of 384 and 1,536 samples, FP64 signal and audit files matched v1.9.4.7 byte for byte within each tested backend. On the larger Linux fixture with four requested threads, median elapsed time fell from 5.915 to 5.009 seconds on CPU and from 11.472 to 9.296 seconds on CUDA. Each median used two runs. The earlier CUDA version processed host rows serially. Windows CPU timings varied between trials. Measure a representative workload before changing concurrency for a full cohort.

See the [conditional scan guide](https://github.com/robbyjo/GPU_eQTL/blob/v1.9.4.8/docs/CONDITIONAL_CIS.md) and [benchmark commands and results](https://github.com/robbyjo/GPU_eQTL/pull/96).

## Release verification

The clean build and the packaged JAR each passed 447 tests. The four optional oneMKL tests passed in a separate profile. On the 384-sample fixture, FP64 signal and audit files matched v1.9.4.7 within each of the CPU, CUDA and OpenCL backends. All three public downloads matched their original hashes. [Full verification record](https://robbyjo.github.io/GPU_eQTL/release-1.9.4.8/verification.json)
