/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.HexFormat;

/** Benchmark only final assembly of many small synthetic checkpoint parts. */
public final class CheckpointAssemblyBenchmark {
    public static void main(String[] args) throws Exception {
        Path root = Path.of(args[0]);
        int count = Integer.parseInt(args[1]);
        int runs = Integer.parseInt(args[2]);
        boolean packed = Boolean.parseBoolean(args[3]);
        StringBuilder expected = new StringBuilder("header").append(System.lineSeparator());
        var checkpoint = QAnalysisCheckpoint.open(root.resolve("checkpoint"), "benchmark", count, false, true);
        for (int i = 0; i < count; i++) {
            String row = "variant" + i + ",trait" + i + ",0.25\n";
            checkpoint.writeBlock(i, w -> w.write(row));
            expected.append(row);
        }
        if (packed) checkpoint.compactCompleted();
        byte[] reference = expected.toString().getBytes(StandardCharsets.UTF_8);
        Path output = root.resolve("result.csv");
        for (int run = 0; run <= runs; run++) {
            long start = System.nanoTime();
            checkpoint.assemble(output, "header");
            long elapsed = System.nanoTime() - start;
            if (!java.util.Arrays.equals(reference, Files.readAllBytes(output)))
                throw new AssertionError("Assembled output differs from the reference");
            System.out.printf(java.util.Locale.ROOT, "%s run=%d ms=%.3f%n",
                packed ? "packed" : "loose", run, elapsed / 1e6);
        }
        System.out.println("sha256=" + HexFormat.of().formatHex(
            MessageDigest.getInstance("SHA-256").digest(reference)));
    }
}
