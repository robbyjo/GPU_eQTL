# GPU eQTL 1.9.3.1

This release includes [PR #50](https://github.com/robbyjo/GPU_eQTL/pull/50), fixing concurrent CUDA startup. JCuda 12.6 extracts packaged native libraries with fixed filenames; simultaneous JVMs using one temporary directory could load an incomplete file.

CUDA startup now initializes the four backend bindings once under a lock, using a unique extraction directory. It restores `java.io.tmpdir` even if initialization fails and leaves existing shared native caches untouched. Mapped libraries remain available for the process lifetime; exit cleanup is best effort on Windows. CUDA still requires the compatible system driver/runtime, cuBLAS and, for genotype-outer exact-pattern analysis, NVRTC described in the [installation guide](https://github.com/robbyjo/GPU_eQTL/blob/master/docs/USER_GUIDE.md#download-and-first-run).

**Compatibility:** kernels, FP64/FP32 behavior, models, filters and checkpoint/cache identities are unchanged from v1.9.3. Existing compatible v1.9.3 results, checkpoints and null caches can be reused. When skipping versions, retain the earlier set, pooled and BCF upgrade requirements: set analyses from v1.9.2.8 or earlier need fresh result/checkpoint paths, and pooled analyses from v1.9.2.7 or earlier need fresh result/checkpoint paths and refitted nulls. Preserve earlier results and diagnostic state.

The reviewed local suite completed 286 tests: 281 passed, five optional skips, no failures/errors. It exercised private extraction and property restoration, concurrent child JVMs, CUDA/OpenCL numerical references, native OpenBLAS, portable Java and checkpoint/resume. The public release verification record identifies the exact-artifact cold-start and compatibility checks.

Concurrent CUDA hardware qualification is on Windows with an RTX 2080. Hosted Linux/Java17 tests cover hardware-independent regressions; concurrent Linux CUDA hardware, other vendors, concurrent multi-GPU throughput and full-cohort performance remain unvalidated for this release. No production deployment or restart is part of publication.

## Verification runtime correction

The Maven review and release gates ran on Eclipse Adoptium 21.0.4 with Java 17 bytecode as the compilation target. Packaged-JAR tests and probes ran on Oracle Java 25. The release manifest's `java` field reports the Java 25 runtime found on `PATH` for backend smoke; Maven used `JAVA_HOME` pointing to Java 21.0.4. Earlier reporting that labeled the Maven gate as JDK25 was incorrect. Retained JUnit XML confirms the two runtimes. This correction changes reporting only; the release tag, JAR, checksums and test outcomes are unchanged.
