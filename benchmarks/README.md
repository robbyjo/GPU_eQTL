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
