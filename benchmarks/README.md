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
javac --release 17 -cp target/gpu-eqtl-1.9.4.4-all.jar \
  -d /tmp/pooled-rotation-classes \
  benchmarks/gov/nih/eqtl/PooledRotationBenchmark.java
java -Xmx4g -Deqtl.cpu.blas=openblas -Deqtl.cpu.threads=4 \
  -cp /tmp/pooled-rotation-classes:target/gpu-eqtl-1.9.4.4-all.jar \
  gov.nih.eqtl.PooledRotationBenchmark 4096 5
```

Use `;` instead of `:` in the Windows class path. The optional arguments are
predictor rows and repetitions (at least three). JSON output includes individual
timings, medians, numerical equality, a result digest and JVM/engine metadata.
This isolates small-family rotation plus its result allocation. It excludes
input parsing, geometry creation, REML, association products, checkpointing and
cache I/O, and does not predict whole-cohort runtime. Mixed large/small blocks,
missing masks and the native/portable paths have separate vector-reference tests.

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
