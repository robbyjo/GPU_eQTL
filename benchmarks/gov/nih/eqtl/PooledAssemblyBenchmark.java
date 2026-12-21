/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import java.util.stream.IntStream;

/** Time signed assembly separately from generation, archive creation and output verification. */
public final class PooledAssemblyBenchmark {
    public static void main(String[] args) throws Exception {
        Path root = Path.of(args[0]);
        int count = Integer.parseInt(args[1]), runs = Integer.parseInt(args[2]);
        boolean packed = Boolean.parseBoolean(args[3]);
        if (count < 1 || count > 256 || runs < 1) throw new IllegalArgumentException("Expected 1..256 parts and positive runs");
        Path output = root.resolve("result.csv");
        MessageDigest expected = MessageDigest.getInstance("SHA-256");
        expected.update(("header" + System.lineSeparator()).getBytes(StandardCharsets.UTF_8));
        try (var cp = QPooledResultCheckpoint.open(root.resolve("checkpoint"), "benchmark", count, false)) {
            cp.writeBlocks(IntStream.range(0, count).toArray(), writers -> {
                for (int i = 0; i < count; i++) {
                    String rows = ("variant" + i + ",trait" + i + ",0.25\n").repeat(4096);
                    writers[i].write(rows);
                    expected.update(rows.getBytes(StandardCharsets.UTF_8));
                }
            });
            if (packed) cp.compactCompleted();
        }
        byte[] reference = expected.digest();
        try (var cp = QPooledResultCheckpoint.open(root.resolve("checkpoint"), "benchmark", count, true)) {
            for (int run = 0; run <= runs; run++) {
                long start = System.nanoTime();
                cp.assemble(output, "header");
                long elapsed = System.nanoTime() - start;
                MessageDigest actual = MessageDigest.getInstance("SHA-256");
                try (var input = new DigestInputStream(Files.newInputStream(output), actual)) {
                    input.transferTo(OutputStream.nullOutputStream());
                }
                if (!Arrays.equals(reference, actual.digest())) throw new AssertionError("Assembled output differs");
                System.out.printf(Locale.ROOT, "%s run=%d ms=%.3f%n", packed ? "packed" : "loose", run, elapsed / 1e6);
            }
        }
        System.out.println("bytes=" + Files.size(output) + " sha256=" + HexFormat.of().formatHex(reference));
    }
}
