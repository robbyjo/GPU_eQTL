# Raw matrix cache writer benchmark

This synthetic component benchmark generates FP64 rows and times cache creation.
It requires Java 17 and no native backend or input dataset. SHA-256 is computed
after timing. Each invocation rebuilds its cache; use a scratch directory with
at least 600 MB free for the default 8,192 rows and 9,000 samples.

From the repository root on a POSIX shell:

```sh
mkdir -p /tmp/raw-cache-benchmark-classes
javac --release 17 -d /tmp/raw-cache-benchmark-classes \
  src/gov/nih/eqtl/io/QMatrixRowSource.java \
  src/gov/nih/eqtl/io/QRawMatrixCache.java \
  benchmarks/gov/nih/eqtl/io/RawMatrixCacheWriteBenchmark.java
java -cp /tmp/raw-cache-benchmark-classes \
  gov.nih.eqtl.io.RawMatrixCacheWriteBenchmark /tmp/raw-cache-benchmark 8192 9000
```

Compile the same benchmark with the baseline cache implementation into a separate
class directory to compare versions. Interleave multiple runs under comparable
host/storage load and check that the file sizes and SHA-256 hashes agree.
The timer includes synthetic row generation and cache opening, and excludes
hashing, native computation, association testing, and durable-storage fsync.
These timings do not establish an end-to-end analysis speedup or completion ETA.

# Pooled pedigree rotation locality

`gov/nih/eqtl/PooledRotationBenchmark.java` compares the retained original
block-first traversal with predictor-first traversal for small pedigree blocks.
It creates a deterministic synthetic 8,955-sample, rank-55 design with shuffled
small families, checks every output value for bit equality, warms up both paths,
and interleaves repeated timings. The FHS/WHI/CARDIA labels and sample counts are
simulation parameters; no cohort genotypes or pedigree records are used.

Build the application JAR, then run from the repository root on a POSIX shell:

```sh
mkdir -p /tmp/pooled-rotation-classes
javac --release 17 -cp target/gpu-eqtl-1.9.4.6-all.jar \
  -d /tmp/pooled-rotation-classes \
  benchmarks/gov/nih/eqtl/PooledRotationBenchmark.java
java -Xmx4g -Deqtl.cpu.blas=openblas -Deqtl.cpu.threads=4 \
  -cp /tmp/pooled-rotation-classes:target/gpu-eqtl-1.9.4.6-all.jar \
  gov.nih.eqtl.PooledRotationBenchmark 4096 5
```

Use `;` instead of `:` in the Windows class path. The optional arguments are
predictor rows and repetitions (at least three). JSON output includes individual
timings, medians, numerical equality, a result digest and JVM/engine metadata.
This isolates small-family rotation plus its result allocation. It excludes
input parsing, geometry creation, REML, association products, checkpointing and
cache I/O, and does not predict whole-cohort runtime. Mixed large/small blocks,
missing masks and the native/portable paths have separate vector-reference tests.

To compare one worker with four on the current predictor-first implementation,
append a third argument, for example `PooledRotationBenchmark 1024 7 4`.
This mode checks equal output digests and alternates the order of serial and
threaded runs. Omit the third argument to run the historical traversal comparison.

# Partial GPU tiles

To compare GPU transfers on a partial tile, build the application and tests and run
`gov.nih.gpu.GpuBackendBenchmark 1024 2048 512 512` with `target/test-classes` and the
shaded JAR on the classpath. The arguments are sample count, square tile capacity,
submitted trait rows and submitted variant columns. Repeat with `1024 2048 2048 2048`
as a full-tile control. Each backend runs three warm-ups, nine timed calls and a
separate profiled call that checks all four active corners against scalar FP64.

# Checkpoint assembly

The checkpoint benchmark times final assembly with loose or packed synthetic
parts. Run zero warms the JVM. Every repetition compares the output bytes with
an independently constructed result, including row order and line endings.

```sh
mkdir -p /tmp/assembly-classes
javac --release 17 -d /tmp/assembly-classes \
  src/gov/nih/eqtl/QAnalysisCheckpoint.java src/gov/nih/eqtl/QCheckpointArchive.java \
  benchmarks/gov/nih/eqtl/CheckpointAssemblyBenchmark.java
java -Xmx256m -cp /tmp/assembly-classes gov.nih.eqtl.CheckpointAssemblyBenchmark \
  "$(mktemp -d)" 256 5 true
```

Use `false` for loose parts. Use a fresh directory per invocation and compile
the same harness against each revision when comparing assembly times.

For pooled results, use the model-bound digest index and a larger synthetic
payload. This harness checks the SHA-256 of each assembled result outside the
timed section. Run it once with `true` and once with `false` in fresh directories.

```sh
javac --release 17 -cp target/classes -d /tmp/assembly-classes \
  benchmarks/gov/nih/eqtl/PooledAssemblyBenchmark.java
java -Xmx128m -cp /tmp/assembly-classes:target/classes gov.nih.eqtl.PooledAssemblyBenchmark \
  "$(mktemp -d)" 256 5 true
```

# Complete conditional trans CPU timing

Run `python benchmarks/conditional-trans-row-workers.py --jar target/gpu-eqtl-1.9.4.6-all.jar`
from the repository root. The harness generates synthetic genotypes and phenotypes
from the public design fixture and imports the unique signals from a preceding
fixed-null cis fit. It warms each worker setting, alternates full CLI invocations,
uses a fresh null cache and output path per fit, and reports the individual wall times.
The JVM must report a parallel-capable full genotype tile for the threaded trans
runs. The reported limit is a cap. Smaller tiles can use fewer workers, and
the benchmark does not sample simultaneous thread occupancy.
The selected variants and full audit must match byte for byte on every run.
Use `--copies 8 --rows 3072 --pairs 4` for a smaller dataset.

## Conditional rotation cache

Run `python benchmarks/conditional-rotation-cache.py BASELINE.jar CANDIDATE.jar`
to compare complete FP64 conditional trans fits. Both packages must support the
conditional row-worker diagnostic introduced in v1.9.4.5. The default fixture has
2,304 synthetic samples, 6,128 trans predictors and 34 and 73 MiB cache budgets.
Each comparison warms both packages, alternates the fit order over three timed
pairs and requires identical signal tables and audits. Both timings enable profiling.
The candidate must report its retained rotation rows and full-width cache hits.
For partial budgets the harness checks that at least one full tile was served
more than once. The JSON records these counts and both package SHA-256 digests.
Supply `--backend cuda`
or `--backend opencl` to run on that backend. Use `--help` for other sizes and budgets.
