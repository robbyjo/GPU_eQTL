# GPU eQTL 1.9.3.2

This release includes [PR #53](https://github.com/robbyjo/GPU_eQTL/pull/53), accelerating aligned and rotated FP64 raw-cache creation. The writer encodes each row into one reusable big-endian byte buffer, writes the row and updates CRC32 in bulk, with a 1 MiB output buffer.

The version-1 file bytes are unchanged: headers, UTF-8 identifiers, sample order, canonical NaNs, signed zero, numeric values and per-row checksums retain their original representation. Signatures, atomic publication, models, filters, precision and checkpoint identities are unchanged. Existing compatible v1.9.3/v1.9.3.1 caches, results, checkpoints and null state remain reusable. Earlier set, pooled and BCF migration requirements still apply when skipping versions; retain prior outputs and diagnostics.

Writer workspace is one encoded row (eight bytes per aligned sample) plus the output buffer; it does not scale with total cache rows. Independent legacy-writer tests compare complete files across input blocks, permuted samples, floating-point edge cases, UTF-8/NUL identifiers and output-buffer boundaries. Existing corruption and index checks remain. The release verification record identifies exact-artifact comparisons, numerical and resume checks.

The [standalone synthetic benchmark](https://github.com/robbyjo/GPU_eQTL/blob/master/benchmarks/README.md) includes row generation and cache opening, and excludes hashing, association and durable-storage fsync. Its component measurements do not establish full-cohort speedup or completion time. No production deployment or restart is part of publication; hardware and platform qualification are scoped in the verification record.
