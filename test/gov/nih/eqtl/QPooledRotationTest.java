/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class QPooledRotationTest {
    @Test void smallFamilyBatchesMatchIndependentVectorRotationsExactly() throws Exception {
        String previous = System.getProperty("eqtl.cpu.blas");
        try {
            for (String engine : new String[]{"java", "openblas"}) {
                System.setProperty("eqtl.cpu.blas", engine);
                var data = QPooledPedigreeModelTest.data();
                var model = QPooledPedigreeModelTest.model(data);
                for (int omitted : new int[]{0, 7}) {
                    int[] mask = java.util.stream.IntStream.range(0, data.y().length)
                        .filter(i -> omitted == 0 || i % 13 != omitted).toArray();
                    var geometry = model.geometry(mask);
                    for (int count : new int[]{1, 17, 257}) {
                        double[][] input = input(count, mask.length);
                        double[][] before = Arrays.stream(input).map(double[]::clone).toArray(double[][]::new);
                        double[][] actual = geometry.rotateRows(input);
                        assertEquals(count, actual.length);
                        for (int row = 0; row < count; row++) {
                            assertArrayEquals(geometry.rotate(input[row]), actual[row], 0,
                                engine + " row=" + row + " omitted=" + omitted);
                            assertArrayEquals(before[row], input[row], 0,
                                "Rotation must not mutate raw predictors");
                            assertNotSame(input[row], actual[row]);
                        }
                    }
                }
            }
        } finally {
            restore(previous);
        }
    }

    @Test void mixedFamilySizesAndPermutedMasksPreserveBothRotationPaths(@TempDir Path temp) throws Exception {
        String previous = System.getProperty("eqtl.cpu.blas");
        StringBuilder pedigree = new StringBuilder("ID\tSIRE\tDAM\n");
        int next = 0;
        for (int size : new int[]{3, 15, 16, 19}) {
            String father = "P" + next, mother = "M" + next;
            pedigree.append(father).append("\t0\t0\n").append(mother).append("\t0\t0\n");
            for (int i = 0; i < size; i++)
                pedigree.append("S").append(next++).append('\t').append(father).append('\t').append(mother).append('\n');
        }
        Path file = temp.resolve("pedigree.tsv");
        Files.writeString(file, pedigree);
        int n = next + 30, fhs = next;
        double[][] design = new double[n][3];
        String[] group = new String[n], ids = new String[n];
        for (int i = 0; i < n; i++) {
            design[i][0] = 1; design[i][1] = i >= fhs ? 1 : 0; design[i][2] = Math.sin(i * .31);
            group[i] = i < fhs ? "FHS" : "WHI"; ids[i] = i < fhs ? "S" + i : "W" + i;
        }
        try {
            for (String engine : new String[]{"java", "openblas"}) {
                System.setProperty("eqtl.cpu.blas", engine);
                var model = new QPooledPedigreeModel(design, group, "FHS", ids, QMixedModel.readPedigree(file), 1000);
                for (boolean missing : new boolean[]{false, true}) {
                    int[] mask = java.util.stream.IntStream.range(0, n).filter(i -> !missing || i % 11 != 0)
                        .map(i -> n - 1 - i).toArray();
                    var geometry = model.geometry(mask);
                    double[][] input = input(33, mask.length), actual = geometry.rotateRows(input);
                    try (var workers = QConditionalRowWorkers.open(3, null)) {
                        var owned=Arrays.stream(input).map(double[]::clone).toArray(double[][]::new);
                        assertSame(owned, geometry.rotateOwnedRows(owned, workers));
                        for(int row=0; row<owned.length; row++)
                            for(int col=0; col<mask.length; col++)
                                assertEquals(Double.doubleToRawLongBits(actual[row][col]),
                                        Double.doubleToRawLongBits(owned[row][col]));
                    }
                    for (int row = 0; row < input.length; row++) {
                        double[] expected = geometry.rotate(input[row]);
                        assertArrayEquals(expected, actual[row], 2e-12, engine + " missing=" + missing);
                        for (int col = 0; col < mask.length; col++)
                            if (mask[col] < 18 || mask[col] >= fhs)
                                assertEquals(Double.doubleToLongBits(expected[col]), Double.doubleToLongBits(actual[row][col]));
                    }
                }
            }
        } finally {
            restore(previous);
        }
    }

    private static double[][] input(int count, int n) { return input(count, n, 0); }
    private static double[][] input(int count, int n, int first) {
        double[][] result = new double[count][n];
        for (int row = 0; row < count; row++) for (int col = 0; col < n; col++)
            result[row][col] = Math.sin((row + first + 1) * .17 + col * .23) + (col % 3);
        return result;
    }
    private static void restore(String value) {
        if (value == null) System.clearProperty("eqtl.cpu.blas"); else System.setProperty("eqtl.cpu.blas", value);
    }
}
