/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl.io;

import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.HexFormat;
import java.util.stream.IntStream;

/** Synthetic component benchmark; no cohort data, native backend, or association claims. */
public final class RawMatrixCacheWriteBenchmark {
    public static void main(String[] args) throws Exception {
        Path directory = Path.of(args[0]); Files.createDirectories(directory);
        int rows = args.length > 1 ? Integer.parseInt(args[1]) : 8192;
        int samples = args.length > 2 ? Integer.parseInt(args[2]) : 9000;
        String[] ids = IntStream.range(0, samples).mapToObj(i -> "sample-" + i).toArray(String[]::new);
        QMatrixRowSource source = new QMatrixRowSource() {
            public Metadata metadata() { return new Metadata(directory.resolve("synthetic.csv"),
                rows, samples, ids, "synthetic-benchmark"); }
            public BlockReader open(int[] columns) {
                return new BlockReader() {
                    int next;
                    public Block readBlock(int maximumRows) {
                        if (next == rows) return null;
                        int start = next, count = Math.min(maximumRows, rows - next);
                        String[] names = new String[count]; double[][] values = new double[count][columns.length];
                        for (int row = 0; row < count; row++) {
                            names[row] = "variant-" + (start + row);
                            for (int col = 0; col < columns.length; col++)
                                values[row][col] = (((start + row) * 17L + columns[col] * 31L) % 4096 - 2048) / 1024.0;
                        }
                        next += count; return new Block(start, names, values);
                    }
                    public void close() { }
                };
            }
        };
        long start = System.nanoTime();
        try (var cache = QRawMatrixCache.openOrBuild(directory, "synthetic-cache-benchmark-v1",
                source, null, 256, true)) {
            double seconds = (System.nanoTime() - start) / 1e9;
            MessageDigest digest = MessageDigest.getInstance("SHA-256");
            try (InputStream input = Files.newInputStream(cache.path())) {
                byte[] buffer = new byte[1 << 20]; int count;
                while ((count = input.read(buffer)) != -1) digest.update(buffer, 0, count);
            }
            System.out.printf(java.util.Locale.ROOT,
                "rows=%d samples=%d bytes=%d seconds=%.6f sha256=%s%n",
                rows, samples, Files.size(cache.path()), seconds, HexFormat.of().formatHex(digest.digest()));
        }
    }
}
