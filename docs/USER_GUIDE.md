# GPU eQTL user guide

Install GPU eQTL, choose a compute backend, and prepare an analysis. For every option and its INI equivalent, use the [command-line reference](COMMAND_LINE_REFERENCE.md). Release summaries and upgrade instructions live on the [Updates page](https://robbyjo.github.io/GPU_eQTL/updates.html).

## Download and first run

1. Install **Java 17 or newer**. Check it with `java -version`. A JDK is needed only when building from source.
2. Open the [latest release](https://github.com/robbyjo/GPU_eQTL/releases/latest) and download the **universal JAR**, `SHA256SUMS`, and `RELEASE-MANIFEST.txt` into one folder. Compare the JAR's SHA-256 with `SHA256SUMS` using `Get-FileHash -Algorithm SHA256 FILE` in PowerShell or `shasum -a 256 FILE` on Linux/macOS.
3. From that folder, check the CPU backend. A GPU is optional; OpenBLAS is bundled for supported desktop platforms.

```text
java --enable-native-access=ALL-UNNAMED -jar gpu-eqtl-1.9.4.6-universal.jar --backend cpu --printbackendinfo
```

These download examples use v1.9.4.4; substitute the filename you downloaded. Source builds instead produce `target/gpu-eqtl-1.9.4.6-all.jar`. The longer examples below use that source-build path, so replace it with your downloaded JAR path when needed.

For a first CSV analysis, each matrix needs a header of sample IDs and a first column of row IDs. Replace the example paths with your own files. Validate identifiers and alignment before running associations:

```text
java --enable-native-access=ALL-UNNAMED -jar gpu-eqtl-1.9.4.6-universal.jar --backend cpu --genotype genotype.csv --expression expression.csv --output results.csv --validate-only
```

Add the covariates and model settings appropriate to your analysis, then repeat the same command without `--validate-only` to compute associations. See [analysis examples](COMMAND_LINE_REFERENCE.md#examples) for covariates, VCF/BCF input, and bounded-memory runs. To use GPU discovery, omit `--backend cpu` after installing the required [CUDA](#install-the-cuda-126-runtime-libraries) or OpenCL runtime. FP64 is the default; FP32 is an explicit approximate mode.

## Find a topic

- [Build and test](#build-and-test), [CUDA installation](#install-the-cuda-126-runtime-libraries), and [Eclipse](#eclipse)
- [Compute backends](#inspect-and-select-compute-backends) and [precision, sizing, and multiple GPUs](#precision-automatic-sizing-and-multiple-gpus)
- [Run an analysis](#run-an-analysis), [missing values](#matrix-roles-and-missing-values), and [sample alignment](#sample-id-alignment-and-covariates)
- [VCF/BCF input](#vcfgz-and-bcf-genotype-input), [streaming and caches](#bounded-ram-matrix-mode), [profiling](#performance-profiling), and [resume](#checkpoint-and-resume)
- [Rare-variant set tests](SET_TEST_FOUNDATION.md), [related set tests](RELATED_SET_TESTS.md), [spectral REML](SPECTRAL_SET_NULL.md), and [mixed models](MIXED_MODELS.md)
- [Pooled pedigree-block score analysis](POOLED_PEDIGREE_SCORE.md): cohort residual variances, exact observed masks and optional cis windows
- [Conditional SNP selection and fixed-null covariance](CONDITIONAL_CIS.md#fixed-null-covariance-opt-in)

## Backend and analysis overview

The application targets Java 17 and has selectable compute backends behind a vendor-neutral API:

| Setting | Implementation | Intended hardware |
| --- | --- | --- |
| `auto` (default) | CUDA-first discovery, OpenCL fallback, then CPU fallback | Mixed machines; avoids running the same NVIDIA card twice |
| `cuda` | JCuda 12.6.0 and cuBLAS DGEMM/SGEMM | NVIDIA GPUs |
| `opencl` | JOCL 2.0.6 and the production OpenCL C kernel | NVIDIA, AMD, or Intel GPUs exposed by an OpenCL driver |
| `cpu` | oneMKL 2026.1 or OpenBLAS 0.3.34 through JavaCPP 1.5.14, with a pure-Java fallback | Systems without a usable GPU, and reproducibility/diagnostic runs |

Automatic discovery uses CUDA for a usable NVIDIA device and also includes distinct OpenCL devices from other vendors. It filters those devices for the requested precision. If no eligible GPU remains, it selects one CPU context and prints a conspicuous performance warning. CPU is never mixed into an otherwise usable multi-GPU run. If CUDA cannot initialize, NVIDIA OpenCL remains available as a fallback. A native HIP/ROCm backend is not included yet; AMD cards currently use JOCL/OpenCL.

The real-valued eQTL calculation defaults to FP64 and is validated through CUDA, OpenCL, native oneMKL/OpenBLAS, and portable Java engines against the same scalar reference. Fixed-effect QR decomposition and rank validation remain on the CPU. By default, headered-CSV analyses apply the large block projection `Y - (Y Q) Q^T` on the selected compute backend; CUDA and the native CPU engines use two BLAS multiplications, while OpenCL uses two projection kernels. `--residualization cpu` retains the prior scalar FP64 projector. The legacy categorical-SNP path remains disabled; the CUDA and CPU backends currently implement `eqtlReal` only.

`precision = fp32` or `--precision fp32` uses SGEMM/a `float` OpenCL kernel and, when GPU residualization is selected, FP32 projection. Standardization, prepared-cache storage, effects, test statistics, and p-values remain FP64. Selecting CPU residualization keeps covariate adjustment FP64 even when the association product is FP32. This permits OpenCL execution on Intel Iris Xe devices that lack native FP64, provided their installed driver exposes a usable OpenCL GPU.

Genotype-outer exact-pattern analysis verifies finite correlation excursions between `1e-8` and `1e-6` beyond either end of `[-1, 1]` with scalar CPU QR on the same observed samples and predictor replacements. The verified correlation and scales drive thresholds and inference; the `1e-6` window is not a clamping allowance. Correlation, predictor scale, and prepared-trait scale must agree within `1e-6`, or the block fails with predictor/trait/pattern identifiers. Successful blocks report their verification count. Larger excursions and non-finite statistics remain fatal. Version 1.9.0.2 preserves completed checkpoint parts because previously accepted correlations retain their existing calculation. See the [1.9.0.2 release notes](RELEASE_NOTES_1.9.0.2.md).

For ordinary and exact-pattern analyses, four-decimal full-statistic output preserves infinite t statistics and log10 p-values for perfect correlations. When upgrading from v1.9.4, use fresh result and checkpoint paths for `--simplify-output` runs that include full statistics. Ordinary row identifiers containing commas, quotes or line breaks are now quoted in result CSV files. Use fresh result paths for those identifiers as well. Prepared inputs with ordinary identifiers remain reusable.

The legacy INI format remains supported, and every analysis setting now also has a command-line form. Headered CSV matrices are validated before computation: blank or duplicate row/sample IDs are fatal, genotype and expression samples are explicitly reordered, and a covariate table may bridge different ID namespaces. Text covariates are automatically one-hot encoded using the lexicographically first level as the reference; numeric-looking factors can be forced with `--factor-covariates`. Rank-deficient covariate models stop before analysis.

Headered CSV genotype and expression matrices can also be processed in bounded-RAM blocks. The first run creates indexed FP64 cache files after validation, reordering, covariate residualization, and standardization. GPU projection broadcasts the small Q matrix once to each context and prepares independent input blocks concurrently across selected devices while writing cache rows in source order. Later runs with the same source metadata, sample order, covariate projection, and preprocessing mode reuse those prepared rows instead of reparsing or reprocessing the CSV. Each cache row has an integrity checksum. Indexed VCF/BCF regions are supported as described below; SNP interactions and forward selection remain on the roadmap.

Cohort-aware ordinary eQTL analysis uses `--cohort-model cohorts.tsv --cohort-column Cohort`. It builds one fixed-effect block per cohort, optionally pre-whitens familial/repeated observations, and applies the identical transformation to genotype and expression before combining sample columns. The resulting effect remains a pooled per-effect-allele dosage effect: effect alleles must be harmonized, and expression units must be comparable or deliberately precision-scaled before input. Every run writes `<output>.cohorts.tsv`; see the cohort section below for the exact TSV contract and current limitations.

Rare-variant weighted burden, SKAT, and SKAT-O are FP64 command-line modes selected with `--analysis burden|skat|skat-o`. They support explicit variant-set TSVs, chromosome-local sliding windows, and indexed VCF/BCF regions. CUDA/OpenCL execute burden aggregation, genotype scores, and score-covariance products through the existing backends; scalar FP64 references remain available. Add `--pedigree` or `--relationship-matrix` for a fitted REML null with relatedness incorporated in both scores and their variance. `--trait-missing pattern` analyzes each transcript's observed samples, retaining ratios of zero and one and refitting the null on the correctly subset relationship matrices. SKAT-O now defaults to joint rho-grid integration with explicit convergence diagnostics, resolving stringent tails without a simulation-count floor; optional correlated-null simulation remains available. Set/trait audit records and version-6 checkpoints bind the exact sample/model state. See the [set definitions and policies](SET_TEST_FOUNDATION.md) and [related-set implementation, commands, validation and limits](RELATED_SET_TESTS.md).

## Build and test

Install a Java 17 or newer JDK. Maven itself does not have to be installed because the repository includes a checksum-pinned wrapper.

On Windows:

```powershell
.\mvnw.cmd clean package
```

On Linux or macOS:

```sh
./mvnw clean package
```

The runnable jar is `target/gpu-eqtl-1.9.4.6-all.jar`. It includes the Java dependencies, JCuda/JOCL bindings, and OpenBLAS natives for Windows x64, Linux x64/ARM64, and macOS x64/ARM64. v1.9.2.6 and later JARs explicitly include both Linux x64 and Windows x64 JCuda/cuBLAS JNI bindings regardless of the build host; earlier published JARs may contain only the build host's JNI bindings. Users on the supported desktop platforms can copy the one jar and run it without installing BLAS. It does not bundle GPU drivers, CUDA, cuBLAS, NVRTC, or an OpenCL ICD. CUDA therefore still needs a compatible NVIDIA driver plus CUDA runtime/cuBLAS installation; CUDA genotype-outer exact-pattern analysis additionally needs the matching NVRTC runtime compiler. OpenCL needs the vendor's ICD and compiler. On an unbundled platform, CPU `auto` falls back to the slower pure-Java engine.

Reproducible platform packaging, checksums, license verification, and host smoke gates are documented in [docs/RELEASE_CHECKLIST.md](RELEASE_CHECKLIST.md); see [v1.9.2 release notes](RELEASE_NOTES_1.9.2.md) for changes and validation limits.

Hardware-independent CPU tests always run. CUDA and OpenCL FP64/FP32 numerical tests skip cleanly when their respective runtime/device is unavailable. A platform-gated test also verifies that the matching bundled OpenBLAS native loads on each supported desktop target.

### Install the CUDA 12.6 runtime libraries

For the NVIDIA CUDA backend on Windows or Linux x86-64, use **[NVIDIA CUDA Toolkit 12.6](https://developer.nvidia.com/cuda-12-6-0-download-archive)**. GPU eQTL uses JCuda 12.6.0; its JAR includes the Java/JNI bindings but not NVIDIA's runtime libraries. The download above is the full Toolkit installer, from which you can select the runtime components.

1. Install a compatible NVIDIA driver. A current driver supporting your GPU is recommended; keep an already installed newer driver when adding Toolkit 12.6. NVIDIA's [12.6 GA driver baseline](https://docs.nvidia.com/cuda/archive/12.6.0/cuda-toolkit-release-notes/index.html#cuda-driver) is 560.76 on Windows or 560.28.03 on Linux. Older CUDA 12 drivers have minor-compatibility restrictions, particularly for the NVRTC-generated PTX used by exact-pattern analysis.
2. Select your operating system and architecture on the CUDA 12.6 download page. Install the CUDA Runtime (cudart), cuBLAS and cuBLASLt, and NVRTC with its builtins library. On Windows, these are available through the installer's CUDA Runtime selection; on Linux, follow NVIDIA's instructions for the versioned 12.6 toolkit/library packages. The compiler tools and IDE integration are not needed to run the JAR; NVRTC is required for genotype-outer exact-pattern CUDA analysis.
3. Make the 12.6 libraries discoverable by the Java process. For a standard Windows installation, open PowerShell and run:

   ```powershell
   $env:PATH = 'C:\Program Files\NVIDIA GPU Computing Toolkit\CUDA\v12.6\bin;' + $env:PATH
   java -jar .\gpu-eqtl-1.9.4.6-universal.jar --printbackendinfo
   ```

   For a standard Linux installation whose libraries are not already on the loader search path:

   ```sh
   export LD_LIBRARY_PATH="/usr/local/cuda-12.6/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
   java -jar ./gpu-eqtl-1.9.4.6-universal.jar --printbackendinfo
   ```

   Adjust the directory for a custom installation. These commands change only the current shell environment. When building from source, substitute `target/gpu-eqtl-1.9.4.6-all.jar` for the downloaded JAR.
4. Confirm the output lists `cuda` as usable and identifies your NVIDIA GPU. Subsequent analyses can use `--backend cuda` to require CUDA explicitly. Automatic mode may otherwise select OpenCL or CPU if CUDA cannot load.

A CUDA 13-capable **driver** can run this CUDA 12 application, but installing **Toolkit 13 alone** does not supply its CUDA 12 libraries. Toolkit 12.6 can coexist with a newer toolkit; no driver downgrade is needed. The CUDA version displayed by `nvidia-smi` describes driver capability, not which toolkit libraries Java can load. CPU and OpenCL users do not need the CUDA Toolkit.

CUDA startup initializes the four bindings used by the backend once under a lock. Packaged bindings are extracted into a unique directory below `java.io.tmpdir`, preventing simultaneous JVMs from loading partially extracted shared files. The original temporary-directory property is restored even on failure, and existing shared native caches are left untouched. Exit cleanup is best effort: Windows can retain mapped DLL files after a process exits. The system CUDA runtime requirements above still apply.

### Optional oneMKL platform builds

The ordinary build remains the portable OpenBLAS distribution. Separate profiles create oneMKL-enabled jars for x64 Windows or Linux without modifying that default artifact:

```powershell
.\mvnw.cmd -Pcpu-mkl-windows-x86_64 package
java '-Deqtl.cpu.blas=mkl' --enable-native-access=ALL-UNNAMED `
  -jar target-mkl-windows-x86_64\gpu-eqtl-1.9.4.6-mkl-windows-x86_64-all.jar `
  --backend cpu --printbackendinfo
```

```sh
./mvnw -Pcpu-mkl-linux-x86_64 package
java -Deqtl.cpu.blas=mkl --enable-native-access=ALL-UNNAMED \
  -jar target-mkl-linux-x86_64/gpu-eqtl-1.9.4.6-mkl-linux-x86_64-all.jar \
  --backend cpu --printbackendinfo
```

Each profile includes only its matching oneMKL and OpenBLAS x64 natives. `auto` prefers oneMKL when its native runtime is present, then OpenBLAS, then portable Java. Intel permits binary oneMKL redistribution under the Intel Simplified Software License. GPU eQTL remains GPLv3 and adds a narrow GPLv3 Section 7 permission for combining Roby Joehanes-owned portions with oneMKL; see [`LICENSE_EXCEPTION`](../LICENSE_EXCEPTION). Intel's terms remain in force for its binaries. The exact oneMKL 2026.1 license, oneMKL incorporated-code notices, and Intel OpenMP notices are reproduced in [`THIRD_PARTY_LICENSES`](../THIRD_PARTY_LICENSES). All shaded jars package the GPL, exception, and vendor notices under `META-INF`. See Intel's [oneMKL license FAQ](https://www.intel.com/content/www/us/en/developer/articles/tool/onemkl-license-faq.html) and the GNU project's [GPL-incompatible library guidance](https://www.gnu.org/licenses/gpl-faq.html#GPLIncompatibleLibs).

## Eclipse

Use an Eclipse installation with Maven Integration for Eclipse (m2e) and a Java 17 or newer JDK. Import this directory with **File → Import → Maven → Existing Maven Projects**.

If the project was already open before the Maven metadata was added, select the project and run **Maven → Update Project…** (`Alt+F5`), enable **Force Update of Snapshots/Releases**, and then run **Project → Clean…**. Eclipse should show **Maven Dependencies** in the project tree and use the `JavaSE-17` execution environment.

The custom multi-delimiter JavaCSV jar remains attached directly with its source archive; JCuda, JOCL, OpenBLAS/oneMKL JavaCPP bindings, legacy JDistlib, Commons Compress, and JUnit are supplied by Maven. The Maven build also incorporates SHA-256-pinned JLinAlg 0.3.6 and modern JDistlib 0.10.2 Java namespaces; see [dependency details](MIXED_MODELS.md#dependency-packaging-and-verification). The oneMKL native runtime is present only in an explicitly selected evaluation profile.

## Inspect and select compute backends

Automatic selection is the default:

```powershell
java -jar target\gpu-eqtl-1.9.4.6-all.jar --printbackendinfo
```

Force a backend with the application argument:

```powershell
java -jar target\gpu-eqtl-1.9.4.6-all.jar --backend cuda --printbackendinfo
java -jar target\gpu-eqtl-1.9.4.6-all.jar --backend opencl --printbackendinfo
java -jar target\gpu-eqtl-1.9.4.6-all.jar --backend cpu --printbackendinfo
```

The equivalent system property remains supported in PowerShell (quote the `-D` argument):

```powershell
java '-Deqtl.gpu.backend=cuda' -jar target\gpu-eqtl-1.9.4.6-all.jar --printbackendinfo
java '-Deqtl.gpu.backend=opencl' -jar target\gpu-eqtl-1.9.4.6-all.jar --printbackendinfo
java '-Deqtl.gpu.backend=cpu' -jar target\gpu-eqtl-1.9.4.6-all.jar --printbackendinfo
```

In POSIX shells, the same property does not need PowerShell quoting:

```sh
java -Deqtl.gpu.backend=cpu -jar target/gpu-eqtl-1.9.4.6-all.jar --printbackendinfo
```

`--gpu-backend` and `--printgpuinfo` remain compatibility aliases. CPU `auto` tries oneMKL when its profile natives are present, then bundled OpenBLAS, then portable Java. Force its behavior for diagnostics with `-Deqtl.cpu.blas=mkl`, `openblas`, or `java`; explicitly selected native engines fail rather than silently changing implementations. Native BLAS requests `max(1, logical processors - 1)` threads by default; override that independent inner pool with `-Deqtl.cpu.threads=N`. This is a request, subject to the native library's build limit and the operation's useful parallelism.

The published 1.9.0.2 universal JAR's Linux x64 OpenBLAS library was verified to have `MAX_THREADS=64`: requesting 96 cannot make that binary use 96 BLAS threads. Its thread-count display also echoes the request, and its thread setter can target a separate OpenBLAS instance from GEMM. Version 1.9.0.3 uses one OpenBLAS instance for both and labels the requested count explicitly; it retains the bundled library's build limit.

For the published v1.9.0.2 JAR, set both `OPENBLAS_NUM_THREADS=N` in the launching environment and `-Deqtl.cpu.threads=N` before `-jar` to limit both instances on future runs. Application `--threads` controls outer work, not this native pool; genotype-outer CPU exact-pattern analysis has one worker/context, with serial Java processing between BLAS calls. Concurrent JVMs share the same CPUs, so budget their BLAS threads together. A single job requiring more than 64 BLAS threads needs a native build supporting that count, such as an appropriately packaged oneMKL build or rebuilt OpenBLAS; benchmark representative tiles before assuming more threads improve throughput.

Recent Java runtimes may print a warning when a JNI binding loads. Add `--enable-native-access=ALL-UNNAMED` before `-jar` to suppress it. Java 17 remains the compilation target.

A manual, transfer-inclusive comparison is available after the build. Its results are indicative rather than a substitute for benchmarking a representative analysis:

```powershell
java --enable-native-access=ALL-UNNAMED -cp 'target\test-classes;target\gpu-eqtl-1.9.4.6-all.jar' gov.nih.gpu.GpuBackendBenchmark
```

## Precision, automatic sizing, and multiple GPUs

FP64 is the default. Select FP32 explicitly in an INI file or on the command line:

```ini
precision = fp32
```

```powershell
  --precision fp32
```

Fixed-effect residualization is selected independently:

```ini
residualization = auto
```

```powershell
  --residualization {auto|gpu|cpu}
```

`auto` and `gpu` use the selected compute contexts for headered-CSV preparation; this includes OpenBLAS when the analysis backend is CPU. Residualization mode `cpu` retains the previous scalar FP64 projector and its cache signatures. QR decomposition, pivot/rank decisions, and degrees-of-freedom accounting are identical in all three modes. The full `N x N` projection matrix is never formed.

FP32 changes results slightly and should not be substituted silently for an established FP64 pipeline. On the representative 128-SNP by 128-trait WHI subset (2,005 samples; 16,384 associations), CUDA FP32 versus FP64 had maximum absolute differences of `5.59e-9` in R-squared, `1.03e-8` in effect, `9.70e-7` in t, and `2.51e-6` in log10 p. Both modes selected the same 11 associations at p <= `1e-4`. A larger 4,096-SNP by 8,192-trait study (33,554,432 associations) found one FP32-only result at that reporting boundary; among the 48,948 common reported results, maximum absolute differences were `9.73e-7` in R-squared, `5.71e-7` in effect, `1.11e-4` in t, and `9.90e-4` in log10 p.

The same larger study directly compared the new projector. GPU FP64 and CPU FP64 residualization selected the same 48,948 associations; maximum absolute differences were `9.99e-16` in R-squared, `3.77e-15` in effect, `1.25e-13` in t, and `7.96e-13` in log10 p. Within FP32, GPU versus CPU projection selected the same 48,949 associations; maximum differences were `4.24e-7`, `1.84e-6`, `6.89e-5`, and `4.08e-4`, respectively. These are bounded accuracy studies, not guarantees for every matrix or threshold; revalidate important borderline associations in FP64.

When `block_size`/`--block-size` is omitted or zero, the application reads total VRAM and maximum-allocation limits from every selected GPU. It chooses one block size supported by the least-capable device, accounting for both input tiles, the quadratic result tile, FP32 versus FP64 element size, VRAM headroom, the per-allocation limit, and Java's array-size limit. It also caps the target result allocation at 1 GiB because consuming all available VRAM with one quadratic tile is usually slower and much harder on host memory. When the genotype matrix is smaller than the memory limit, the recommendation retains up to four genotype jobs per selected GPU so one oversized tile does not eliminate packing/post-processing overlap. The choice and its limiting reason are printed before computation; an explicit block size remains an override.

When `num_threads`/`--threads` is omitted or zero, bounded-RAM mode uses up to four workers per GPU to overlap cache reads, packing, GPU execution, and result processing; full-memory mode uses up to two. The bounded-RAM recommendation estimates prepared inputs, packed precision-specific inputs, and the result array per worker, retains JVM-heap headroom, is capped by required genotype jobs, and leaves one CPU core free. Explicit values remain supported, with warnings for idle GPUs, CPU oversubscription, or a streamed configuration estimated to consume more than 75% of the available JVM heap.

For CPU analysis, automatic block sizing uses available JVM heap and a 256-MiB result-tile target rather than pretending heap is VRAM. The application uses one exclusive CPU context: full-memory runs use one pipeline worker, and streamed runs may use two so cache preparation/result handling can overlap the native multiplication. oneMKL/OpenBLAS has its own inner thread pool as described above. Setting many application `--threads` does not create concurrent BLAS products and usually only adds memory pressure.

All distinct usable GPUs are opened, with one exclusive context per device. Association jobs and GPU cache preparation reserve contexts from shared exclusive pools, so a multi-GPU system uses multiple devices concurrently when JVM heap can safely hold their in-flight preparation blocks. Each device keeps one projection copy while preparation is active, and those temporary buffers are released before association tiles are allocated. Automatic discovery suppresses only the duplicate OpenCL representation of an NVIDIA device already selected through CUDA. On mixed-capacity systems, automatic block sizing follows the smallest selected GPU. Use `--backend cuda`, `opencl`, or `cpu` when you intentionally want only one backend family.

The old `lambda` INI setting no longer controls memory or result storage and is ignored with a compatibility notice. It should be removed from new configurations.

## Run an analysis

The exhaustive [command-line reference](COMMAND_LINE_REFERENCE.md) includes a table of every accepted option, its default, legacy INI key, aliases, limitations, and copyable examples. The examples below introduce the most common workflows.

With automatic backend selection:

```powershell
java -jar target\gpu-eqtl-1.9.4.6-all.jar path\to\analysis.ini
```

The equivalent migration form is `--config`; command-line options override values read from the INI file:

```powershell
java --enable-native-access=ALL-UNNAMED -jar target\gpu-eqtl-1.9.4.6-all.jar `
  --config path\to\analysis.ini `
  --gpu-backend cuda `
  --threads 4
```

A run no longer needs an INI file:

```powershell
java --enable-native-access=ALL-UNNAMED -jar target\gpu-eqtl-1.9.4.6-all.jar `
  --genotype genotype.csv `
  --expression expression.csv `
  --covariates covariates.csv `
  --output results.csv `
  --fixed-covariates Age,Batch,PC1,PC2 `
  --threshold pval 1e-4 `
  --precision fp64 `
  --residualization auto
```

Omitting `--block-size` and `--threads` in this example enables the device-aware recommendations described above.

### Matrix roles and missing values

The same engine may analyze genotype, expression, methylation, proteomics, or another continuous matrix. Declare the roles instead of asking the program to infer them from the values:

```powershell
  --predictor-type genotype --trait-type expression
```

Accepted types are `genotype`, `expression`, `methylation`, `proteomics`, and `continuous`. The historical `--genotype`/`--expression` names and INI files retain genotype/expression defaults for compatibility. The generic `--predictor` and `--traits` spellings require `--predictor-type` and `--trait-type`, respectively. The declared type is reported in the missingness audit and controls whether genotype-only local-pattern imputation is allowed. It does not inspect a large matrix to guess its biological meaning.

Blank fields and the tokens `NA`, `N/A`, `null`, `NaN`, and `.` are missing in delimited matrices. Every modern headered-matrix run writes an atomic tab-separated missingness audit to `<output>.missingness.tsv`; change it with `--missingness-qc-output FILE`. The report includes matrix summaries, exact trait-row missingness patterns, affected row IDs, per-sample counts, and selected-covariate counts. The exact matrix scans are also saved under `<cache-dir>/missingness` and reused after checksum, source metadata/parser tag, selected-sample identity, and sample-order validation; `--rebuild-cache` forces a rescan. Use `--inspect-missingness` to write the report and stop before GPU initialization.

The defaults reflect the common case of scant genotype missingness and expression-side missingness:

- Predictor missing values use row-mean imputation (`--predictor-missing mean`). The mean is computed over the samples actually used for the trait missingness pattern, rather than copied from the larger aligned cohort. For genotype dosage this is twice the pattern-specific EAF; it is also a defined, conservative policy for non-genotype continuous predictors.
- Trait missing values use exact pattern-wise deletion (`--trait-missing pattern`). Trait rows with the same complete-sample mask share a covariate QR model and report their effective `N` and p-value `DF`. `--trait-pattern-scheduler auto` uses the established pattern-outer path for at most `--max-trait-patterns` masks and switches to the scalable genotype-outer path above that threshold. Genotype-outer reads each predictor block once, computes pattern-specific projection/variance and mean-or-zero predictor filling from FP64 sufficient statistics, and multiplies against one globally prepared, zero-padded trait cache. CUDA/OpenCL finalize replacement, residual sums of squares, filled sums of squares, called counts, and dosage sums on-device; the CPU path uses the same backend-neutral contract. Each successful genotype block commits a matching checksummed pattern-QC part and final assembly writes `<output>.pattern-variant-qc.tsv` with aggregate no-call, monomorphic, missing-genotype, MAF, and MAC decisions per pattern. With `--frequency-scope pattern`, both schedulers now apply MAF/MAC independently inside every exact trait mask and progress counts only active comparisons. Genotype-outer remains FP64-only.
- Samples missing any selected fixed covariate are removed once from all three aligned inputs (`--covariate-missing complete-samples`). Use `error` to require selected covariates to be complete.

Both exact schedulers validate pattern-specific rank and residual DF. `--unestimable-trait-patterns error` is the default; genotype-outer writes `<output>.trait-patterns.tsv` before failing so every mask can be reviewed. Explicit `skip` excludes only audited unestimable trait rows and continues. `--max-trait-patterns` defaults to 256: in automatic mode it is the scheduler-switch threshold, while explicit pattern-outer mode treats it as a safety limit (`0` disables the threshold/limit). Pattern-outer retains its detailed repeated-preparation preflight and first-seen-pattern output order for compatibility.

Genotype-outer remains more expensive than complete-trait analysis because every genotype block must be evaluated against every exact sample/covariate mask. The on-device compact finalizer removes the former large `X'g` downloads. On the batch1234 2,048-variant CSV fixture with 16,862 masks, 512-row genotype blocks completed 358,621,184 comparisons in 230.43 seconds of analysis wall time and retained the same identifiers/N/DF as 256-, 1,024-, and 2,048-row runs. This is a workload-specific RTX 2080 measurement, not a universal block default; a full incomplete-trait chromosome remains a long operational run even though it is no longer blocked on the former host-transfer design.

Predictor and trait alternatives are `error`, `mean`, `zero`, and `exclude-row`. `exclude-row` removes an entire predictor or trait row containing any missing value. Trait `pattern` performs dynamic complete-case selection; predictor `pattern` is intentionally rejected because it would create a separate sample set for every predictor-trait combination.

For sparse missing genotypes, `--predictor-missing local-pattern --predictor-flanks 1` enables a bounded-memory local proxy. It compares the sample's observed dosages at the requested number of variants on each side, finds called donors with the nearest flanking dosage pattern, and averages tied nearest donor dosages. It never averages the flanking SNP dosages themselves. `CHROM:POS...` row identifiers are validated for contiguous, nondecreasing genomic order and chromosome boundaries are respected. If location annotations are absent, the program explicitly warns that it is trusting input row order; if no comparable donor exists it warns and falls back to the row mean. This is inexpensive nearest-pattern imputation, not phasing, LD modeling, or reference-panel imputation, so important analyses should compare it with mean or a standard externally imputed genotype source.

With exact trait deletion, `local-pattern` chooses donors and computes its fallback mean only among samples observed for that trait. It uses original calls for both steps. VCF/BCF frequency filters and missingness counts use the raw calls before filling. If genotypes also have missing values, use `--trait-pattern-scheduler pattern` within the configured pattern limit. The genotype-outer scheduler shares one tile across masks and cannot represent different nearest donors for each mask. This combination now fails during preflight, including when automatic scheduling selects genotype-outer. Mask-specific mean and zero filling remain available with either scheduler.

After upgrading from v1.9.4.6, use fresh result and checkpoint paths for `local-pattern` analyses. Older CSV runs could use excluded samples in a fallback mean or donor search. The new local-pattern prepared cache identity covers the corrected rule and the number of flanking variants. Existing compatible raw dosage caches remain reusable.

### Cohort-aware joint eQTL analysis

The cohort model is a tab-separated file with one row per exact level of `--cohort-column`. Required columns are `COHORT` and `FIXED_COVARIATES`; optional columns are `FACTOR_COVARIATES`, `SUBJECT_COLUMN`, `REPEATED_POLICY`, `WITHIN_SUBJECT_CORRELATION`, and `COVARIANCE_FILE`. Covariate lists in this TSV are comma-separated. Common `--fixed-covariates` and `--factor-covariates`, when supplied, are added to every cohort's local model.

```text
COHORT FIXED_COVARIATES SUBJECT_COLUMN REPEATED_POLICY  WITHIN_SUBJECT_CORRELATION
FHS    Age,Sex,PC1     family_id     independent
CARDIA Age,Exam,Batch  participant   compound-symmetry 0.25
WHI    Age,PC1,PC2                    independent
```

The actual file must use tabs. `independent` uses identity covariance. `compound-symmetry` requires a subject column and a correlation in `[0,1)`; equal subject IDs receive that within-subject covariance. `one-per-subject` documents an already aggregated analysis and rejects duplicate subject IDs rather than silently choosing or averaging rows. `COVARIANCE_FILE` names a CSV/TSV symmetric positive-definite matrix whose row/column IDs exactly match that cohort's aligned genotype sample IDs. A covariance file and compound-symmetry cannot both be specified.

Each local design includes its own intercept. Designs are assembled block-diagonally and, when covariance is present, both the design and every genotype/expression row are transformed by the same Cholesky solve before FP64 QR projection. Stacking those transformed columns is algebraically the same as summing cohort-block cross-products; a deterministic test enforces that equivalence. Prepared-cache signatures include the cohort transformation and delegate residualizer, so incompatible cohort/covariance settings cannot reuse a cache.

Current limitations are explicit: cohort mode is ordinary eQTL only, not burden/SKAT/SKAT-O; covariance whitening requires complete, mean-filled, zero-filled, or excluded trait rows because exact post-whitening trait masks are not yet defined; and heterogeneity/leave-one-cohort-out statistics are not yet emitted. This supplied-covariance cohort mode remains GLS. Separate [fitted mixed-model modes](MIXED_MODELS.md) estimate random/pedigree variance components from the trait.

Aligned and rotated raw FP64 caches use bulk row encoding and CRC32 writes while retaining the version-1 bytes, sample order, canonical NaNs and checksums. Existing compatible caches remain reusable. Writer workspace is one encoded row (eight bytes per aligned sample) plus a 1 MiB output buffer. The [synthetic writer benchmark](../benchmarks/README.md) measures cache creation, not association throughput.

### Cache inspection and recoverable pruning

Cache lifecycle commands skip compute-backend initialization. Inspection computes a SHA-256 readability digest for recognized artifacts and reports cache type, path, bytes, modification time, integrity, and planned action:

```powershell
java -jar target\gpu-eqtl-1.9.4.6-all.jar `
  --cache-dir work\cache --inspect-cache --cache-report work\cache-report.tsv
```

Pruning is dry-run unless explicitly applied:

```powershell
java -jar target\gpu-eqtl-1.9.4.6-all.jar `
  --cache-dir work\cache --prune-cache --prune-cache-older-than-days 30

java -jar target\gpu-eqtl-1.9.4.6-all.jar `
  --cache-dir work\cache --prune-cache --prune-cache-older-than-days 30 `
  --apply-cache-prune
```

Choose a new report path or an existing cache inventory. Only known cache extensions and their recognized temporary files are candidates. The inventory preserves generic `.part` and `.partial` files because they may contain completed or interrupted analysis blocks. Unrelated files, unreadable/empty artifacts, and files under an active lock scope are retained. Apply mode moves candidates into a timestamped `<cache-dir>/.trash` tree while preserving relative paths; it does not permanently delete them.

### VCF.gz and BCF genotype input

Genotypes may be read from plain VCF, gzip/BGZF-compressed VCF, or BCF 2.1/2.2 while expression remains a headered delimited matrix. Variant input uses the same metadata/block interface, sample-ID alignment, prepared cache, checkpoint, full-memory path, and bounded-RAM path as CSV. For example:

```powershell
java --enable-native-access=ALL-UNNAMED -jar target\gpu-eqtl-1.9.4.6-all.jar `
  --genotype cohort.vcf.gz `
  --genotype-format vcf `
  --genotype-field auto `
  --genotype-missing mean `
  --min-maf 0.01 `
  --min-mac 20 `
  --variant-qc-output cohort.variant-qc.tsv `
  --variant-qc-checkpoint cohort.variant-qc.checkpoint `
  --variant-qc-threads 0 `
  --expression expression.csv `
  --covariates covariates.csv `
  --fixed-covariates Age,Batch,PC1,PC2 `
  --output results.csv `
  --genotype-block-rows 10240
```

`--genotype-format auto` infers VCF/BCF from `.vcf`, `.vcf.gz`, and `.bcf`; otherwise it retains CSV behavior. `--genotype-field auto` chooses header-declared `DS` first and falls back to `GT`. Force either field with `--genotype-field DS` or `GT`. VCF/BCF calls remain missing through the common QC scan and are then handled by `--predictor-missing`; the compatibility spelling `--genotype-missing` selects the same policy. Predictor mean imputation is the default. Use `error` to require complete calls, `exclude-row`/`exclude-variant` to remove the variant, `zero` for an explicit zero fill, or `local-pattern` for the documented flanking proxy.

The current variant model is biallelic, diploid, and additive. Multiallelic records are excluded by default and annotated as such; use `--multiallelic error` to make one fatal. Monomorphic variants are always detected, reported, and excluded because their standardized association row is undefined. `--min-mac` defaults to 20 for VCF/BCF analysis; specify `--min-mac 0` to disable that default. `--min-maf` accepts values from 0 through 0.5 and defaults to 0 (disabled). When both thresholds are positive a variant must pass both, so a MAF-only analysis should explicitly use `--min-mac 0`. MAC may be fractional for imputed dosages. Singletons and doubletons are identified only when the computed MAC is within numerical tolerance of one or two. The effective thresholds and whether MAC came from the default are printed before the QC scan and are part of the checkpoint/cache signatures.

By default, `--frequency-scope aligned` applies MAF/MAC once to the final genotype-expression-covariate aligned cohort; HWE is always cohort-level QC. Exact trait patterns still recompute their genotype mean, variance, EAF/MAF/MAC, and monomorphic status, and skip only variant-pattern combinations that become constant. Use `--frequency-scope pattern` with `--trait-missing pattern` to apply `--min-maf`/`--min-mac` independently after each trait sample mask. In that mode the cohort QC report retains frequency-filter candidates and records why they would have failed the aligned filter. The compact `<output>.pattern-variant-qc.tsv` summary records effective N and included/monomorphic/MAF/MAC counts per pattern. This explicit mode can test different variant sets for different traits, so use it only when that is the intended scientific contract.

Every VCF/BCF analysis performs an aligned-sample QC scan and writes a tab-separated variant report, defaulting to `<output>.variants.tsv`. `--variant-qc-output FILE` changes its location. It contains the canonical association identifier `CHROM:POS:REF:ALT`, rs ID, REF, ALT, original VCF FILTER, selected field, called/missing counts, effect-allele count and allele number, squared-dosage sum, EAF, MAF, MAC, exact biallelic HWE p-value, diploid hom-ref/heterozygous/hom-alt counts, classification, inclusion status, exclusion reason, region-set membership, frequency scope, and any aligned-cohort frequency reason. These sufficient statistics are persisted in the resumable checkpoint. HWE uses available diploid `GT` calls even when `DS` supplies the association dosage; it is `NA` when no usable GT calls exist. Original VCF FILTER values are annotated but are not an implicit analysis filter.

A GT dosage requires both diploid alleles. Half-calls such as `0/.`, `./1`, and `1|.` follow the configured missing-dosage policy and contribute no alleles to GT-based AC/AN or HWE. The QC column `partial_gt_samples` counts aligned, unfiltered, partially called diploid genotypes on each biallelic record. When DS supplies the dosage, a valid DS remains usable on a half-called GT. Called non-diploid GT dosage inputs remain unsupported.

When upgrading from v1.9.4 or earlier, use fresh association result and checkpoint paths for VCF/BCF runs whose resolved dosage field is GT and whose corrected QC contains any positive `partial_gt_samples`, including on excluded biallelic records. Raw and prepared cache identities account for this correction. The GT marker is preserved when QC resumes.

The corrected exact HWE test uses a relative tie tolerance for rare genotype tables. A variant with missing dosage in every selected sample still reports HWE when usable hard calls exist. The first VCF/BCF run after upgrading from v1.9.4 computes a fresh variant-QC checkpoint automatically. Preserve prior QC reports separately if you need to compare them.

For VCF dosage analysis with a reordered sample alignment, QC workers now sum fractional dosages in the same aligned order as the one-worker reference. This can change a borderline MAF/MAC decision or the last bits of a mean-filled dosage. Use fresh result and checkpoint paths for these analyses when upgrading from v1.9.4. The raw and prepared cache signatures distinguish the corrected dosage order.

QC is parallelized across variants after sample alignment. `--variant-qc-threads 0` (the default) automatically selects a bounded worker count, normally leaving one logical processor free and capping the pool at 8; multi-core machines use at least two variant workers. Set a positive value to override it, or `1` for the sequential HTSJDK reference path. The cap reflects a 4,746-sample benchmark where throughput plateaued at eight workers; more threads increased contention without improving throughput. The INI equivalent is `variant_qc_threads`. VCF traversal and compressed input remain sequential, but workers directly scan only the raw FORMAT, GT, DS, and FT fields needed for aligned-sample dosage counts, MAF/MAC classification, and exact HWE; they do not allocate a full HTSJDK `Genotype` object and attribute structures for every sample. BCF genotype expansion remains on the reader thread because its lazy decoder shares mutable builders. The bounded queue retains up to four in-flight records per worker and the completion summary reports measured average active worker tasks and the count of low-allocation VCF QC parses. Completed records are still consumed in source order, so the QC report, duplicate detection, retained-variant order, and later association identifiers are deterministic. Matrix-header samples excluded by alignment do not contribute to dosage/QC calculations. The direct path is continuously compared byte-for-byte with the one-worker HTSJDK path for sorted/unsorted sample headers, sample subsets, filtered and partial calls, changing FORMAT layouts, and missing values. The first scan retains only a compact inclusion/EAF decision per input record; later source passes reuse those decisions rather than recomputing frequency and HWE.

The aligned-sample QC scan is resumable. Ordered batches are committed atomically under `<variant-qc-output>.checkpoint/<signature>/` by default; `--variant-qc-checkpoint DIR` (INI: `variant_qc_checkpoint`) changes the root. The signature includes the normalized genotype path, source and index size/modification time, resolved VCF/BCF field and filtering policies, normalized regions, complete header sample list, and final aligned sample indices/order. A policy, file/index metadata, region, or alignment change therefore starts a separate state directory instead of silently reusing obsolete EAF/MAF/MAC/HWE decisions. Do not edit checkpoint parts. A process lock rejects simultaneous writers to the same signature. Indexed region scans and sorted-header VCF/BCF inputs seek directly to the last durable canonical variant and verify that boundary. For an unrestricted VCF whose header samples are unsorted, HTSJDK's indexed reader would eagerly decode genotypes serially; resume instead validates the completed compressed prefix without genotype expansion and then continues through the direct parallel QC path. This prefix pass reports progress and does not recompute completed frequency/HWE results. A fully completed matching checkpoint is loaded directly and can recreate a missing QC TSV without opening a full variant-record pass. Checkpoints are retained intentionally for later reruns; remove a signature directory only when its analysis will not be resumed.

#### Indexed regions and sets

BGZF VCF plus tabix (`.tbi`) and BCF/VCF plus an HTSJDK Tribble index (`.idx`) support true interval queries. A neighboring index is detected automatically; use `--variant-index FILE` to specify it. Production comparison against bcftools 1.24 covered overlapping interval unions, exact membership/order, aligned-sample AC/AN/NS, MAF/HWE, and interrupted BCF restart; tabix VCF and Tribble-indexed BCF produced byte-identical QC. Standard bcftools CSI (`.csi`) is recognized as an index candidate but is not yet decoded by the current pure-Java HTSJDK reader; region queries with an unsupported CSI fail before analysis rather than silently scanning the whole file. For unrestricted input, an otherwise unsupported neighboring CSI is ignored in favor of the valid sequential source. Plain gzip VCF remains valid for unrestricted sequential analysis but cannot service a region request.

Inline regions are one-based and inclusive, repeatable, and may have a set ID:

```powershell
  --region APOE=chr19:44900000-45000000 `
  --region nearby=chr19:44800000-45100000
```

`--regions-file FILE` accepts tab-separated `CHROM START END` or `SET_ID CHROM START END` rows, with an optional matching header. The default is one-based inclusive; `--region-coordinates bed` interprets file rows as zero-based half-open BED coordinates. Exact contig names are preferred; an unambiguous `chr` prefix or mitochondrial `M`/`MT` alias is normalized to the source. Query intervals are sorted in source-contig order and merged to prevent duplicate variant rows, while the QC report preserves all overlapping set IDs in definition order. Duplicate definitions are harmless, one variant may belong to several sets, and empty sets are warned and listed in the run summary. Canonical association IDs and within-source variant order do not change.

Large variant passes report progress approximately every 15 seconds (or every million input records, whichever comes first). The aligned-sample QC pass reports records scanned, variants retained, elapsed time, and throughput; its total is not known until that first pass ends. Later sequential missingness and cache-building rereads also report percentage and ETA using the input-record count learned during QC. These counts describe decoded VCF/BCF records rather than compressed bytes. The final QC report is assembled atomically from the durable checkpoint parts only after a complete scan.

Association computation also reports a start marker and progress approximately every 15 seconds. It counts actual variant–trait comparisons rather than padded GPU cells and prints completed/total comparisons, percentage, elapsed time, current-run throughput, and ETA. Streamed, full-memory, multi-device, CPU, and exact trait-pattern passes use the same thread-safe counter. Genotype-outer exact-pattern scans show genotype row count x expression row count as an approximate upper bound from the start, with a percentage and approximate ETA; the discovered eligible count is shown separately. Pattern-specific exclusions can make the final exact total smaller. A resumed streamed analysis starts at the exact comparison count represented by completed genotype-block checkpoints, while reused work is excluded from the current-run throughput estimate.

#### VCF/BCF preprocessing without association

Use `--preprocess-only` to perform sample alignment, selected-covariate validation, aligned-sample variant QC, MAF/MAC filtering, missingness reporting, and creation of a checksummed aligned FP64 dosage cache, then stop before compute-backend initialization and association. Expression and any selected covariates remain required because frequency statistics and the cache must describe the actual aligned analysis samples. `--output` is optional in this mode.

```powershell
java --enable-native-access=ALL-UNNAMED -jar target\gpu-eqtl-1.9.4.6-all.jar `
  --genotype cohort.vcf.gz `
  --genotype-format vcf `
  --genotype-field auto `
  --expression expression.csv `
  --covariates covariates.csv `
  --fixed-covariates Age,Batch,PC1,PC2 `
  --sample-alignment covariate-subset `
  --min-mac 20 `
  --cache-dir D:\eqtl-cache `
  --variant-qc-output cohort.variant-qc.tsv `
  --preprocess-only
```

Without explicit report paths, preprocessing writes `<genotype>.variants.tsv` and `<genotype>.missingness.tsv`. The raw cache is placed under `<cache-dir>/aligned-raw`; without `--cache-dir`, it uses `.gpu-eqtl-cache` beside the output, or beside the genotype when no output is requested. A later ordinary analysis automatically uses the matching raw cache instead of decoding the VCF/BCF again. Reuse requires the same source/index metadata, genotype field, regions, variant-inclusion policy, aligned sample order, MAF/MAC settings, and cache directory. Mean versus zero filling may safely share the raw cache because replacement occurs later in a separately signed prepared cache. To avoid repeating the initial QC scan as well, keep the same explicit `--variant-qc-output` and `--variant-qc-checkpoint` paths on the later analysis. `--rebuild-cache` forces replacement. The INI equivalent is `preprocess_only = true`.

Variant QC and aligned-scope frequency filters are computed over the final aligned analysis samples after validating unique header IDs and applying selected-covariate complete-sample removal. This is important under `covariate-subset`: VCF-only samples cannot make an analysis-set monomorphic or rare variant pass MAF/MAC filtering. The QC file's called/missing counts, EAF, MAF, MAC, HWE, singleton/doubleton classification, and monomorphic exclusion all describe that aligned set; the console reports its sample count. Strict alignment (the default) requires genotype, trait, and covariate sample sets to agree exactly. An explicitly requested covariate-subset alignment may instead select the canonical covariate rows from a larger genotype or trait header; all covariate samples must still be present and matrix-only extras are counted in the unified missingness/alignment audit. Association output uses the canonical variant identifier so missing or duplicated rs IDs cannot collide. Ordinary bounded-RAM analysis rereads source blocks without materializing the full genotype matrix. Exact trait-pattern VCF/BCF analysis instead creates a persistent aligned raw FP64 cache so the compressed source is decoded only once; budget approximately `8 * aligned_samples * retained_variants` bytes plus row IDs/checksums.

### Sample ID alignment and covariates

If genotype and expression headers use different identifiers, the program searches for covariate columns whose unique values exactly match each header. Ambiguous cases must be resolved explicitly:

```powershell
  --genotype-id-column NWDID --expression-id-column TORID
```

Use `--predictor-id-strip-prefix X` or `--trait-id-strip-prefix X` to remove a literal leading prefix before matching IDs. The prefix is removed only where it is present; IDs that do not start with it are unchanged. Blank IDs or collisions created by the transformation are fatal. The compatibility aliases are `--genotype-id-strip-prefix` and `--expression-id-strip-prefix`, and the INI keys are `predictor_id_strip_prefix` and `trait_id_strip_prefix`.

When a VCF contains a superset of the samples represented by the covariate rows, opt in explicitly:

```powershell
  --sample-alignment covariate-subset `
  --genotype-id-column framid `
  --expression-id-column SampleName `
  --trait-id-strip-prefix X
```

`strict` remains the default. `covariate-subset` never computes a silent intersection: every covariate ID must occur exactly once in each normalized matrix header. Matrix-only exclusions, transformed prefix counts, bridge columns, and reorder counts are written as `ALIGNMENT` records in the missingness QC file.

Use `--validate-only` to scan all row/sample IDs, resolve alignment, encode covariates, check model rank, and report degrees of freedom without running the association analysis. Unlike `--preprocess-only`, validation does not create an aligned raw VCF/BCF dosage cache.

### Bounded-RAM matrix mode

Set either block-row option to enable the streamed path; an omitted block-row value falls back to `--block-size`. Values are rounded up to the 16-row GPU tile boundary.

```powershell
java --enable-native-access=ALL-UNNAMED -jar target\gpu-eqtl-1.9.4.6-all.jar `
  --config path\to\analysis.ini `
  --genotype-block-rows 10240 `
  --expression-block-rows 10240
```

The same settings can be added to an INI file as `genotype_block_rows` and `expression_block_rows`. ID bridge columns are `genotype_id_column` and `expression_id_column`. Plain CSV, `.csv.gz`, and `.csv.bz2` matrix sources are supported by the delimited metadata/block reader; VCF/VCF.gz/BCF uses the variant reader described above. CSV headers and a first-column row identifier are required for validation and streaming; legacy headerless genotype CSV files continue through the old full-memory loader.

By default, caches are placed in `.gpu-eqtl-cache` beside the output file. Choose another location, preferably fast local SSD storage, with:

```powershell
  --cache-dir D:\eqtl-cache
```

Use `--rebuild-cache` after an intentional forced rebuild. Cache signatures include the input path, size, modification time, row/sample metadata, column permutation, covariate projection, and GPU projection precision/backend family when applicable. A changed signature creates a different cache rather than silently reusing incompatible prepared values. Switching an existing run from CPU to automatic GPU residualization therefore creates a new cache; use `--residualization cpu` to reuse the prior CPU-prepared cache. Old cache versions are not automatically deleted. For the complete WHI chromosome example, allow roughly 6–7 GB of additional uncompressed cache storage.

Prepared rows are encoded and decoded in checksummed bulk records. This preserves the existing cache format and per-row CRC validation while avoiding a file operation and checksum update for every individual double. Caches created by the earlier version remain reusable.

Prepared traits can remain resident in heap memory while genotype blocks stream:

```powershell
  --genotype-block-rows 10240 `
  --expression-block-rows 10240 `
  --trait-cache memory
```

This does not residualize the trait matrix again. The source is aligned, residualized, standardized, and checksummed once while its reusable FP64 prepared cache is built; memory mode then reads that prepared cache once and retains its row blocks for every genotype block. GPU association still consumes bounded trait tiles. `--trait-cache auto` is the default and chooses memory only when the JVM heap can hold the complete prepared traits plus all configured worker buffers and conservative headroom; otherwise it reports the estimate and uses disk. `--trait-cache disk` always uses indexed disk reads. Explicit `memory` fails before association with `-Xmx`/block/thread guidance when the estimate is unsafe. INI files use `trait_cache = auto|memory|disk`.

For 114,406 traits by 4,746 samples, the numeric FP64 values alone require about 4.05 GiB, before Java row/identifier overhead and active worker buffers. Therefore “in memory” means once-prepared, chunk-built host residency—not one monolithic GPU projection or one giant GPU allocation. Genotype-outer exact deletion residualizes each trait once within its own mask, pads excluded samples with zero, and stores all estimable traits in one reusable prepared cache. Pattern-outer compatibility mode still prepares one cache per mask.

### Performance profiling

Add `--profile` to print phase totals for metadata/alignment, aligned-sample variant QC, cache creation and reads, accelerated residualization setup/upload/compute/download, host packing, association context wait, backend buffer setup/upload/compute/download, CPU statistics/result writing, and final assembly. The stable CSV phase names retain their historical `gpu_` prefix even in CPU mode; host-only CPU executions correctly report zero upload/download bytes and time. Variant QC is a subphase of metadata/alignment; worker-phase totals can overlap and therefore need not sum to wall time. Add `--profile-output FILE` to write the same measurements as CSV; specifying a profile output also enables profiling.

```powershell
java --enable-native-access=ALL-UNNAMED -jar target\gpu-eqtl-1.9.4.6-all.jar `
  --config path\to\analysis.ini `
  --profile `
  --profile-output run-profile.csv
```

The INI equivalents are `profile = true` and `profile_output = run-profile.csv`. GPU profiling adds synchronization needed to separate upload, compute, and download time, so use the reported breakdown diagnostically and compare complete wall times for throughput decisions.

### Checkpoint and resume

Keep results, profiles and QC reports outside the analysis checkpoint tree and any sibling `.pattern-qc`, `.uncommitted` or `.owner.lock` paths used by the analysis. A shared variant QC root can hold sibling reports outside its signature directories. The program checks these destinations before writing reports.

Variant QC uses ASCII digits for new part names and can read older localized digits. Reopen the matching checkpoint to regenerate any header-only report from an affected run. Missing, duplicate or incomplete parts in a completed checkpoint stop export and preserve the previous report.

Pooled assembly verifies the model-bound digest while copying each part into a temporary output. Packed parts also retain the archive CRC, SHA-256 and conflicting-copy checks. A failed check prevents publication of that file. Existing pooled storage formats are unchanged.

Bounded-RAM analyses write one atomic result part per genotype block. Only a completely written part is considered finished, and final output is assembled in genotype-block order. On success the temporary checkpoint directory is removed. If execution stops, rerun the identical command with `--resume`:

```powershell
java --enable-native-access=ALL-UNNAMED -jar target\gpu-eqtl-1.9.4.6-all.jar `
  --config path\to\analysis.ini `
  --genotype-block-rows 10240 `
  --expression-block-rows 10240 `
  --resume
```

The default directory is `<output-file>.checkpoint`. `--checkpoint-dir DIR` selects a different location, and `--keep-checkpoints` retains completed parts after successful assembly. Pattern-outer exact deletion commits one ordered result group per mask and nests genotype-block state within each group. Genotype-outer exact deletion instead commits ordinary genotype-block parts spanning all estimable traits; an interrupted identical `--resume` run reuses the signed missingness scan, global prepared trait cache, and completed result blocks. Resume is rejected when input/cache signatures, sample masks/order, covariate values, predictor missing policy, precision, thresholds, degrees of freedom, block sizes, or output modes differ. The corresponding INI keys are `cache_dir`, `rebuild_cache`, `checkpoint_dir`, `resume`, `keep_checkpoints`, `max_trait_patterns`, `trait_pattern_scheduler`, and `unestimable_trait_patterns`.

Run `--help` for a short argument summary, or use the [complete option table and examples](COMMAND_LINE_REFERENCE.md) as the definitive user reference. See [the roadmap](../TODO.md) for the remaining modernization work. The former `library_path` key is no longer used; runtime discovery is handled by the CUDA/OpenCL backends.

See [the contributor guide](../AGENTS.md) for contributor constraints and the ordered roadmap. See [the session history](../SESSION_HISTORY.md) for timestamped changes, verification, and known limitations.

## License

GPU eQTL is distributed under the GNU General Public License version 3. See [`LICENSE`](../LICENSE) for the complete license text. The copyright holder grants the narrow oneMKL linking permission in [`LICENSE_EXCEPTION`](../LICENSE_EXCEPTION) for Roby Joehanes-owned portions of the program.

The default release does not contain Intel oneMKL native binaries. The platform-specific oneMKL artifacts also contain Intel-licensed components governed by the reproduced [`Intel and incorporated-code terms`](../THIRD_PARTY_LICENSES). The exception permits conveying the combined work; it does not relicense or permit modification of Intel's binaries.


## Pooled pedigree score scans

For pooled Gaussian single-SNP analysis with one related cohort and distinct
cohort residual variances, use the opt-in
[pedigree-block score fitter](POOLED_PEDIGREE_SCORE.md). Include cohort, nested
batch indicators and every prespecified expression/genotype PC in the fixed
design. The fitter preserves each trait's exact observed sample mask, reuses
checksummed null fits across chromosomes, and performs FP64 tiled score products
on CUDA/OpenCL/native CPU. PC reconstruction and full-cohort HWE annotation are
preparation steps supplied by the analysis workflow.
