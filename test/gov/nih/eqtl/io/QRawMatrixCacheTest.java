/* Copyright 2026 Roby Joehanes; GNU GPL version 3.0. */
package gov.nih.eqtl.io;

import static gov.nih.utils.QStringUtils.cCommonDelimiter;
import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.ByteArrayOutputStream;
import java.io.DataOutputStream;
import java.io.IOException;
import java.io.RandomAccessFile;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Set;
import java.util.zip.CRC32;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class QRawMatrixCacheTest {
    @TempDir Path temporaryDirectory;

    @Test
    void failedSourceCloseDoesNotPublishRawCache() throws Exception {
        Path directory = temporaryDirectory.resolve("failed-close");
        var source = matrixSource(new String[]{"S1", "S2"}, new String[]{"v1"},
            new double[][]{{0, 2}});
        IOException failure = assertThrows(IOException.class, () ->
            QRawMatrixCache.openOrBuild(directory, "close-failure", failOnClose(source),
                null, 1, false));
        assertEquals("injected source close failure", failure.getMessage());
        try (var files = Files.list(directory)) {
            assertEquals(0, files.count(), "A failed build must leave no published or temporary cache");
        }
    }

    @Test
    void failedRebuildClosePreservesExistingCacheAndIndex() throws Exception {
        Path directory = temporaryDirectory.resolve("failed-rebuild-close");
        var source = matrixSource(new String[]{"S1", "S2"}, new String[]{"v1"},
            new double[][]{{0, 2}});
        Path path;
        try (var cache = QRawMatrixCache.openOrBuild(directory, "close-failure", source,
                null, 1, false)) {
            path = cache.path();
            cache.indexedRowIds();
        }
        Path index = path.resolveSibling(path.getFileName() + ".idx");
        byte[] original = Files.readAllBytes(path), originalIndex = Files.readAllBytes(index);
        var replacement = matrixSource(new String[]{"S1", "S2"}, new String[]{"v1"},
            new double[][]{{2, 0}});
        assertThrows(IOException.class, () -> QRawMatrixCache.openOrBuild(directory,
            "close-failure", failOnClose(replacement), null, 1, true));
        assertArrayEquals(original, Files.readAllBytes(path));
        assertArrayEquals(originalIndex, Files.readAllBytes(index));
        try (var files = Files.list(directory)) {
            assertEquals(2, files.count(), "Failed replacement must remove its temporary file");
        }
    }

    private static QMatrixRowSource failOnClose(QMatrixRowSource source) {
        return new QMatrixRowSource() {
            public Metadata metadata() { return source.metadata(); }
            public BlockReader open(int[] columns) throws IOException {
                BlockReader reader = source.open(columns);
                return new BlockReader() {
                    public Block readBlock(int maximumRows) throws IOException {
                        return reader.readBlock(maximumRows);
                    }
                    public void close() throws IOException {
                        reader.close();
                        throw new IOException("injected source close failure");
                    }
                };
            }
        };
    }

    @Test
    void failedReaderClosePreservesPreparedCacheAndPatternStatistics() throws Exception {
        Path directory = temporaryDirectory.resolve("prepared-and-pattern");
        String signature = "test-signature-for-prepared-cache";
        String[] samples = {"S1", "S2", "S3"};
        String[] ids = {"v"};
        int[] columns = {0, 1, 2};
        var source = matrixSource(samples, ids, new double[][]{{0, 1, 2}});
        var failed = failOnClose(matrixSource(samples, ids, new double[][]{{2, 0, 2}}));
        var policy = gov.nih.eqtl.QMissingValuePolicy.MEAN;
        Path prepared;
        try (var cache = QBinaryMatrixCache.openOrBuild(directory, "Genotype", signature,
                source, columns, null, 1, false)) {
            prepared = cache.path();
        }
        Path statistics = QPatternVariantSource.openOrBuild(directory, "pattern", source, columns,
            policy, false, 0, 0, false).summary().cachePath();
        byte[] originalPrepared = Files.readAllBytes(prepared);
        byte[] originalStatistics = Files.readAllBytes(statistics);
        assertThrows(IOException.class, () -> QBinaryMatrixCache.openOrBuild(directory, "Genotype",
            signature, failed, columns, null, 1, true));
        assertThrows(IOException.class, () -> QPatternVariantSource.openOrBuild(directory, "pattern",
            failed, columns, policy, false, 0, 0, true));
        assertArrayEquals(originalPrepared, Files.readAllBytes(prepared));
        assertArrayEquals(originalStatistics, Files.readAllBytes(statistics));
        try (var files = Files.list(directory)) {
            assertEquals(2, files.count());
        }
    }

    @Test
    void indexedBatchAdmitsOneRecordWiderThanTheScratchLimit() throws Exception {
        // A long ID exceeds the 1 MiB batch target without needing a huge sample matrix.
        String[] ids = {"before", "v".repeat(1 << 20), "after"};
        double[][] data = {{1, 2}, {3, 4}, {5, 6}};
        var source = matrixSource(new String[]{"S1", "S2"}, ids, data);
        try (var cache = QRawMatrixCache.openOrBuild(temporaryDirectory.resolve("wide-row"),
                "wide-row", source, null, 3, false)) {
            var block = cache.readRows(new int[]{0, 1, 2}, null);
            assertArrayEquals(ids, block.rowIds());
            for (int i = 0; i < ids.length; i++)
                assertArrayEquals(data[i], block.values()[i], 0);
        }
    }

    @Test
    void bulkWritesMatchLegacyBytesAcrossBlocksAndFloatingPointEdgeCases() throws Exception {
        String[] samples = {"S0", "S1", "S2", "S3"};
        String[] ids = {"variant-\u03b1", "variant-\u0000", "variant-long-REF-ALT"};
        double[][] values = {{0.0, -0.0, 1.5, Double.longBitsToDouble(0x7ff8000000000042L)},
            {Double.MAX_VALUE, -Double.MAX_VALUE, Double.MIN_VALUE, -Double.MIN_VALUE},
            {Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Math.PI, -.25}};
        int[] aligned = {3, 0, 1, 2};
        var source = matrixSource(samples, ids, values);
        byte[] expected = legacyBytes("legacy-compatible", samples, ids, values, aligned);
        for (int block : new int[] {1, 2, 10}) {
            try (var cache = QRawMatrixCache.openOrBuild(temporaryDirectory.resolve("edge-" + block),
                    "legacy-compatible", source, aligned, block, false)) {
                assertArrayEquals(expected, Files.readAllBytes(cache.path()));
                try (var reader = cache.open(null)) {
                    var actual = reader.readBlock(10);
                    assertArrayEquals(ids, actual.rowIds());
                    for (int row = 0; row < values.length; row++)
                        for (int col = 0; col < aligned.length; col++)
                            assertEquals(Double.doubleToLongBits(values[row][aligned[col]]),
                                Double.doubleToLongBits(actual.values()[row][col]));
                }
            }
        }
    }

    @Test
    void wideRowsPreserveLegacyBytesAcrossTheOutputBufferBoundary() throws Exception {
        int rows = 20, columns = 9000;
        String[] samples = new String[columns], ids = new String[rows];
        double[][] values = new double[rows][columns];
        for (int col = 0; col < columns; col++) samples[col] = "sample-" + col;
        for (int row = 0; row < rows; row++) {
            ids[row] = "variant-" + row;
            for (int col = 0; col < columns; col++) values[row][col] = (row * 17 + col * 31) / 1024.0;
        }
        int[] aligned = java.util.stream.IntStream.range(0, columns).map(c -> columns - c - 1).toArray();
        var source = matrixSource(samples, ids, values);
        try (var cache = QRawMatrixCache.openOrBuild(temporaryDirectory.resolve("wide"),
                "wide-compatible", source, aligned, 7, false)) {
            assertArrayEquals(legacyBytes("wide-compatible", samples, ids, values, aligned),
                Files.readAllBytes(cache.path()));
            int[] allRows = java.util.stream.IntStream.range(0, rows).toArray();
            var indexed = cache.readRows(allRows, null);
            assertArrayEquals(ids, indexed.rowIds());
            for (int r = 0; r < rows; r++)
                for (int c = 0; c < columns; c++)
                    assertEquals(values[r][aligned[c]], indexed.values()[r][c]);
        }
    }

    @Test
    void indexedRunsPreserveRowBoundariesAndSkipUnrequestedCorruption() throws Exception {
        String[] samples = {"s0", "s1", "s2", "s3"};
        String[] ids = {"a", "bb", "unused", "v-\u03b1", "e", "last"};
        double[][] data = {{0, 1, 2, 3}, {4, 5, 6, 7}, {8, 9, 10, 11},
            {12, 13, 14, 15}, {16, 17, 18, 19}, {20, 21, 22, 23}};
        try (var cache = QRawMatrixCache.openOrBuild(temporaryDirectory.resolve("runs"),
                "runs", matrixSource(samples, ids, data), null, 2, false)) {
            assertArrayEquals(ids, cache.indexedRowIds());
            int[] rows = {0, 1, 3, 4, 5};
            // Corrupt only the skipped row. Requesting even an uncorrupted column of it must fail.
            try (var f = new RandomAccessFile(cache.path().toFile(), "rw")) {
                long tail = 0;
                for (int i = 3; i < ids.length; i++)
                    tail += 8 + ids[i].getBytes(StandardCharsets.UTF_8).length + 32;
                f.seek(f.length() - tail - 12);
                f.writeLong(0);
            }
            for (int[] cols : new int[][]{{0, 1, 2, 3}, {1, 2}, {3, 0, 2}, {}}) {
                var block = cache.readRows(rows, cols);
                assertEquals(0, block.rowOffset());
                for (int i = 0; i < rows.length; i++) {
                    assertEquals(ids[rows[i]], block.rowIds()[i]);
                    assertEquals(cols.length, block.values()[i].length);
                    for (int j = 0; j < cols.length; j++)
                        assertEquals(data[rows[i]][cols[j]], block.values()[i][j]);
                }
            }
            assertThrows(IOException.class, () -> cache.readRows(new int[]{1, 2, 3}, new int[]{0}));
            assertThrows(IOException.class, () -> cache.readRows(new int[]{1, 2, 3}, new int[0]));
            assertEquals(4, cache.indexedReadStatistics().selectionCalls());
            assertEquals(20, cache.indexedReadStatistics().selectedRows());
            assertEquals(20 * 32, cache.indexedReadStatistics().numericBytesRead());
            try (var f = new RandomAccessFile(cache.path().toFile(), "rw")) {
                f.setLength(f.length() - 1);
            }
            assertThrows(IOException.class, () -> cache.readRows(new int[]{3, 4, 5}, null));
        }
    }

    @Test
    void contiguousAndSparseReadsPreserveRawFloatingPointBits() throws Exception {
        String[] samples = {"s0", "s1", "s2", "s3"};
        String[] ids = {"first", "second"};
        long[] bits = {0x8000000000000000L, 0x7ff8000000000042L, 1L, 0xfff0000000000000L};
        try (var cache = QRawMatrixCache.openOrBuild(temporaryDirectory.resolve("bits"),
                "bits", matrixSource(samples, ids, new double[2][4]), null, 2, false)) {
            // The normal writer canonicalizes NaN. Build a valid legacy row with a distinct payload.
            var payload = java.nio.ByteBuffer.allocate(32);
            for (long value : bits) payload.putLong(value);
            CRC32 crc = new CRC32();
            crc.update(ids[1].getBytes(StandardCharsets.UTF_8));
            crc.update(payload.array());
            try (var f = new RandomAccessFile(cache.path().toFile(), "rw")) {
                f.seek(f.length() - 36);
                f.write(payload.array());
                f.writeInt((int) crc.getValue());
            }
            for (int[] columns : new int[][]{{0, 1, 2, 3}, {1, 2}, {3, 1, 0}}) {
                var block = cache.readRows(new int[]{1}, columns);
                assertEquals(1, block.rowOffset());
                try (var reader = cache.open(columns)) {
                    var sequential = reader.readBlock(2);
                    for (int i = 0; i < columns.length; i++) {
                        assertEquals(bits[columns[i]], Double.doubleToRawLongBits(block.values()[0][i]));
                        assertEquals(bits[columns[i]], Double.doubleToRawLongBits(sequential.values()[1][i]));
                    }
                }
            }
        }
    }

    private QMatrixRowSource matrixSource(String[] samples, String[] ids, double[][] values) {
        return new QMatrixRowSource() {
            public Metadata metadata() { return new Metadata(temporaryDirectory.resolve("synthetic.csv"),
                ids.length, samples.length, samples, "synthetic-test"); }
            public BlockReader open(int[] columns) {
                return new BlockReader() {
                    int next;
                    public Block readBlock(int maximumRows) {
                        if (next == ids.length) return null;
                        int start = next, count = Math.min(maximumRows, ids.length - next);
                        double[][] selected = new double[count][columns.length];
                        for (int row = 0; row < count; row++)
                            for (int col = 0; col < columns.length; col++)
                                selected[row][col] = values[start + row][columns[col]];
                        next += count;
                        return new Block(start, Arrays.copyOfRange(ids, start, next), selected);
                    }
                    public void close() { }
                };
            }
        };
    }

    /** Independent version-1 reference: original scalar writes and byte-at-a-time CRC. */
    private static byte[] legacyBytes(String signature, String[] samples, String[] ids,
            double[][] values, int[] aligned) throws IOException {
        var bytes = new ByteArrayOutputStream();
        try (var output = new DataOutputStream(bytes)) {
            output.writeInt(0x51524157); output.writeInt(1); writeLegacyString(output, signature);
            output.writeLong(ids.length); output.writeInt(aligned.length);
            for (int col : aligned) writeLegacyString(output, samples[col]);
            for (int row = 0; row < ids.length; row++) {
                byte[] id = ids[row].getBytes(StandardCharsets.UTF_8);
                output.writeInt(id.length); output.write(id);
                CRC32 crc = new CRC32(); crc.update(id);
                for (int col : aligned) {
                    long bits = Double.doubleToLongBits(values[row][col]); output.writeLong(bits);
                    for (int shift = 56; shift >= 0; shift -= 8) crc.update((int) (bits >>> shift) & 0xff);
                }
                output.writeInt((int) crc.getValue());
            }
        }
        return bytes.toByteArray();
    }

    private static void writeLegacyString(DataOutputStream output, String value) throws IOException {
        byte[] bytes = value.getBytes(StandardCharsets.UTF_8); output.writeInt(bytes.length); output.write(bytes);
    }

    @Test
    void preservesAlignedOrderSupportsSubsetsAndDetectsRowCorruption() throws Exception {
        Path csv = temporaryDirectory.resolve("raw.csv");
        Files.writeString(csv, ",S1,S2,S3\nv1,0,1,2\nv2,2,1,0\n");
        QDelimitedMatrixSource source = new QDelimitedMatrixSource(csv, cCommonDelimiter, "#");
        int[] aligned = {2, 0};
        String signature = QRawMatrixCache.signature(source, aligned);
        QRawMatrixCache cache = QRawMatrixCache.openOrBuild(temporaryDirectory.resolve("cache"),
            signature, source, aligned, 1, false);
        QRawMatrixCache reopened = QRawMatrixCache.openIfPresent(
            temporaryDirectory.resolve("cache"), signature, source);
        assertEquals(cache.path(), reopened.path());
        assertNull(QRawMatrixCache.openIfPresent(temporaryDirectory.resolve("absent"),
            signature, source));
        assertArrayEquals(new String[] {"S3", "S1"}, cache.metadata().sampleIds());
        try (QMatrixRowSource.BlockReader reader = cache.open(new int[] {1})) {
            QMatrixRowSource.Block block = reader.readBlock(10);
            assertArrayEquals(new String[] {"v1", "v2"}, block.rowIds());
            assertArrayEquals(new double[] {0}, block.values()[0], 0);
            assertArrayEquals(new double[] {2}, block.values()[1], 0);
            assertNull(reader.readBlock(1));
        }
        QMatrixRowSource.Block selected = cache.readSelected(Set.of("v2"),
            new int[] {1, 0});
        assertArrayEquals(new String[] {"v2"}, selected.rowIds());
        assertArrayEquals(new double[] {2, 0}, selected.values()[0], 0);
        assertEquals(1, cache.indexedReadStatistics().selectionCalls());
        assertEquals(1, cache.indexedReadStatistics().selectedRows());
        assertEquals(2, cache.indexedReadStatistics().indexedRows());
        assertEquals(16, cache.indexedReadStatistics().numericBytesRead());
        assertArrayEquals(new String[]{"v1","v2"},cache.indexedRowIds());
        assertArrayEquals(new double[]{2,0},cache.readRows(new int[]{1},new int[]{1,0}).values()[0]);
        assertEquals(0,cache.readRows(new int[0],null).rowCount());
        for(int[] invalid:new int[][]{{-1},{2},{1,0},{0,0}})
            assertThrows(IllegalArgumentException.class,()->cache.readRows(invalid,null));
        assertThrows(IllegalArgumentException.class,()->cache.readRows(new int[]{0},new int[]{0,0}));
        Path indexPath = cache.path().resolveSibling(
            cache.path().getFileName().toString() + ".idx");
        assertTrue(Files.isRegularFile(indexPath));
        QRawMatrixCache indexedReopen = QRawMatrixCache.open(cache.path(), signature);
        assertArrayEquals(new String[] {"v1"},
            indexedReopen.readSelected(Set.of("v1"), null).rowIds());
        assertTrue(indexedReopen.indexedReadStatistics().persistentIndexReused());

        try (RandomAccessFile file = new RandomAccessFile(indexPath.toFile(), "rw")) {
            file.seek(file.length() - 1);
            file.writeByte(file.readByte() ^ 1);
        }
        QRawMatrixCache rebuiltIndex = QRawMatrixCache.open(cache.path(), signature);
        assertArrayEquals(new String[] {"v2"},
            rebuiltIndex.readSelected(Set.of("v2"), null).rowIds());
        assertTrue(!rebuiltIndex.indexedReadStatistics().persistentIndexReused());
        assertArrayEquals(new String[]{"v1","v2"},rebuiltIndex.indexedRowIds());
        var exact=rebuiltIndex.readRows(new int[]{1},new int[]{1,0});
        assertArrayEquals(new String[]{"v2"},exact.rowIds());
        assertArrayEquals(new double[]{2,0},exact.values()[0]);
        assertThrows(IllegalArgumentException.class,()->rebuiltIndex.readRows(new int[]{1,0},null));
        assertThrows(IllegalArgumentException.class,()->rebuiltIndex.readRows(new int[]{0,0},null));

        try (RandomAccessFile file = new RandomAccessFile(cache.path().toFile(), "rw")) {
            long position = file.length() - 6;
            file.seek(position);
            file.writeByte(file.readByte() ^ 1);
        }
        QRawMatrixCache corrupt = QRawMatrixCache.open(cache.path(), signature);
        assertThrows(IOException.class,()->corrupt.readRows(new int[]{1},null));
        try (QMatrixRowSource.BlockReader reader = corrupt.open(null)) {
            assertThrows(IOException.class, () -> reader.readBlock(10));
        }
    }
}
