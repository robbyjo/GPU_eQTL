/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import gov.nih.gpu.SpectralLinearAlgebra;
import java.lang.reflect.Method;
import java.nio.ByteBuffer;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;

/** Synthetic component benchmark. No inference about whole-analysis throughput. */
public final class PooledRotationBenchmark {
    private record Block(int[] rows, double[] vectors) { }
    private static volatile Object blackhole;

    public static void main(String[] args) throws Exception {
        int rows = args.length > 0 ? Integer.parseInt(args[0]) : 4096;
        int repeats = args.length > 1 ? Integer.parseInt(args[1]) : 5;
        if (rows < 1 || repeats < 3) throw new IllegalArgumentException("Expected positive rows and at least three repeats");
        final int n = 8955, fhs = 4746;
        final long seed = 20261130L;
        Path pedigree = Files.createTempFile("pooled-rotation-synthetic-", ".tsv");
        try {
            StringBuilder text = new StringBuilder("ID\tSIRE\tDAM\n");
            List<String> observed = new ArrayList<>();
            int next = 0, family = 0;
            int[] sizes = {3, 4, 8, 12, 15};
            while (next < fhs) {
                String father = "father-" + family, mother = "mother-" + family;
                text.append(father).append("\t0\t0\n").append(mother).append("\t0\t0\n");
                int size = Math.min(sizes[family % sizes.length], fhs-next);
                for (int i = 0; i < size; i++) {
                    String child = "child-" + next++;
                    observed.add(child);
                    text.append(child).append('\t').append(father).append('\t').append(mother).append('\n');
                }
                family++;
            }
            Collections.shuffle(observed, new Random(seed));
            Files.writeString(pedigree, text);
            double[][] design = new double[n][55];
            String[] groups = new String[n], ids = new String[n];
            for (int i = 0; i < n; i++) {
                groups[i] = i < fhs ? "FHS" : i < fhs+2005 ? "WHI" : "CARDIA";
                ids[i] = i < fhs ? observed.get(i) : "unrelated-" + i;
                design[i][0] = 1;
                design[i][1] = groups[i].equals("WHI") ? 1 : 0;
                design[i][2] = groups[i].equals("CARDIA") ? 1 : 0;
                for (int j = 3; j < 55; j++) design[i][j] = Math.sin((i+1)*(j+1)*.0137);
            }
            var model = new QPooledPedigreeModel(design, groups, "FHS", ids, QMixedModel.readPedigree(pedigree), 1000);
            var geometry = model.geometry(java.util.stream.IntStream.range(0, n).toArray());
            List<Block> blocks = blocks(geometry);
            for (Block block : blocks) if (block.rows.length >= 16) throw new AssertionError("Fixture must contain only small families");
            double[][] input = new double[rows][n];
            for (int a = 0; a < rows; a++) for (int i = 0; i < n; i++)
                input[a][i] = ((a*17L+i*31L+seed)%101)/50.0 - 1;
            if (args.length == 3) {
                compareRowWorkers(geometry, input, repeats, Integer.parseInt(args[2]));
                return;
            }
            String engine = model.engine();
            double[][] expected = legacy(engine, blocks, input), actual = geometry.rotateRows(input);
            for (int a = 0; a < rows; a++) if (!Arrays.equals(expected[a], actual[a])) throw new AssertionError("Rotation bytes differ at row " + a);
            String outputHash = hash(actual);
            expected = null; actual = null;
            for (int i = 0; i < 2; i++) {
                blackhole = legacy(engine, blocks, input);
                blackhole = geometry.rotateRows(input);
            }
            double[] oldTimes = new double[repeats], newTimes = new double[repeats];
            for (int i = 0; i < repeats; i++) {
                if (i%2 == 0) {
                    oldTimes[i] = time(() -> legacy(engine, blocks, input));
                    newTimes[i] = time(() -> geometry.rotateRows(input));
                } else {
                    newTimes[i] = time(() -> geometry.rotateRows(input));
                    oldTimes[i] = time(() -> legacy(engine, blocks, input));
                }
            }
            System.out.printf(Locale.ROOT,
                "{\"scope\":\"synthetic small-family rotation component only; not association throughput\","
                + "\"samples\":%d,\"FHS_synthetic\":%d,\"design_rank\":%d,\"rows\":%d,\"seed\":%d,"
                + "\"pedigree_blocks\":%d,\"bit_identical\":true,\"output_sha256\":%s,\"engine\":%s,"
                + "\"java\":%s,\"os\":%s,\"available_processors\":%d,\"legacy_seconds\":%s,\"locality_seconds\":%s,"
                + "\"legacy_median_seconds\":%.9f,\"locality_median_seconds\":%.9f,\"median_speedup\":%.6f}%n",
                n, fhs, geometry.p, rows, seed, blocks.size(), quote(outputHash), quote(model.engine()),
                quote(System.getProperty("java.runtime.version")), quote(System.getProperty("os.name")),
                Runtime.getRuntime().availableProcessors(), Arrays.toString(oldTimes), Arrays.toString(newTimes),
                median(oldTimes), median(newTimes), median(oldTimes)/median(newTimes));
        } finally {
            Files.deleteIfExists(pedigree);
        }
    }

    private static void compareRowWorkers(QPooledPedigreeModel.Geometry geometry, double[][] input,
            int repeats, int requested) throws Exception {
        if (requested < 2) throw new IllegalArgumentException("Expected at least two row workers");
        try (var workers = QConditionalRowWorkers.open(requested, null)) {
            int effective = workers.workersFor(input.length);
            if (effective < 2)
                throw new IllegalArgumentException("Threaded timing requires at least two workers for this tile");
            String serialHash = hash(geometry.rotateRows(input));
            String parallelHash = hash(geometry.rotateRows(input, workers));
            if (!serialHash.equals(parallelHash)) throw new AssertionError("Threaded rotation differs");
            Run serial = () -> geometry.rotateRows(input);
            Run parallel = () -> geometry.rotateRows(input, workers);
            for (int i = 0; i < 3; i++) { time(serial); time(parallel); }
            double[] one = new double[repeats], several = new double[repeats];
            for (int i = 0; i < repeats; i++) {
                if (i % 2 == 0) { one[i] = time(serial); several[i] = time(parallel); }
                else { several[i] = time(parallel); one[i] = time(serial); }
            }
            System.out.printf(Locale.ROOT,
                "{\"scope\":\"synthetic small-family rotation\",\"requested_threads\":%d,\"effective_threads\":%d,\"available_processors\":%d,"
                + "\"rows\":%d,\"samples\":%d,\"serial_seconds\":%s,\"parallel_seconds\":%s,"
                + "\"median_speedup\":%.6f,\"bit_identical\":true,\"output_sha256\":%s}%n",
                requested, effective, Runtime.getRuntime().availableProcessors(), input.length, input[0].length,
                Arrays.toString(one), Arrays.toString(several), median(one)/median(several), quote(serialHash));
        }
    }

    /** Capture immutable synthetic rotations once; reflection stays outside timings. */
    private static List<Block> blocks(QPooledPedigreeModel.Geometry geometry) throws Exception {
        List<Block> result = new ArrayList<>();
        for (Object block : geometry.rotations) {
            Method rows = block.getClass().getDeclaredMethod("rows"), vectors = block.getClass().getDeclaredMethod("vectors");
            rows.setAccessible(true); vectors.setAccessible(true);
            result.add(new Block((int[])rows.invoke(block), (double[])vectors.invoke(block)));
        }
        return result;
    }

    /** Original block-outer traversal, retained only as this benchmark's baseline. */
    private static double[][] legacy(String engine, List<Block> blocks, double[][] input) {
        double[][] result = Arrays.stream(input).map(double[]::clone).toArray(double[][]::new);
        try (var algebra = SpectralLinearAlgebra.open()) {
            if (!engine.equals(algebra.identity())) throw new AssertionError("Algebra engine changed");
            for (Block block : blocks) {
                int m = block.rows.length;
                for (int a = 0; a < input.length; a++) for (int j = 0; j < m; j++) {
                    double value = 0;
                    for (int i = 0; i < m; i++) value += input[a][block.rows[i]] * block.vectors[i*m+j];
                    result[a][block.rows[j]] = value;
                }
            }
        }
        return result;
    }

    private interface Run { double[][] call(); }
    private static double time(Run run) {
        long start = System.nanoTime();
        blackhole = run.call();
        return (System.nanoTime()-start)/1e9;
    }
    private static double median(double[] source) {
        double[] values = source.clone(); Arrays.sort(values);
        return (values[(values.length-1)/2]+values[values.length/2])/2;
    }
    private static String hash(double[][] values) throws Exception {
        MessageDigest digest = MessageDigest.getInstance("SHA-256");
        ByteBuffer buffer = ByteBuffer.allocate(65536);
        for (double[] row : values) for (double value : row) {
            if (buffer.remaining() < 8) { digest.update(buffer.array(), 0, buffer.position()); buffer.clear(); }
            buffer.putLong(Double.doubleToLongBits(value));
        }
        digest.update(buffer.array(), 0, buffer.position());
        return HexFormat.of().formatHex(digest.digest());
    }
    private static String quote(String value) { return "\""+value.replace("\\", "\\\\").replace("\"", "\\\"")+"\""; }
}
