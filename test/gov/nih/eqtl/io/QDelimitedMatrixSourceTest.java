/* Copyright 2011 Roby Joehanes; GNU GPL version 3.0. */
package gov.nih.eqtl.io;

import static gov.nih.utils.QStringUtils.cCommonDelimiter;
import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class QDelimitedMatrixSourceTest {
    @Test
    void readsMetadataAndReordersEachBlock() throws Exception {
        Path file = Path.of("test/resources/eqtl-reference/genotype.csv");
        QDelimitedMatrixSource source = new QDelimitedMatrixSource(file, cCommonDelimiter, "#");
        assertEquals(3, source.metadata().rowCount());
        assertEquals(8, source.metadata().columnCount());
        assertArrayEquals(new String[] { "G3", "G1", "G8", "G2", "G7", "G4", "G6", "G5" },
            source.metadata().sampleIds());

        int[] canonicalOrder = { 1, 3, 0, 5, 7, 6, 4, 2 };
        try (QMatrixRowSource.BlockReader reader = source.open(canonicalOrder)) {
            QMatrixRowSource.Block first = reader.readBlock(2);
            assertEquals(0, first.rowOffset());
            assertArrayEquals(new String[] { "rs1", "rs2" }, first.rowIds());
            assertArrayEquals(new double[] { 0.1, 0.4, 1.7, 1.4, 1.9, 0.8, 0.2, 1.1 },
                first.values()[0]);
            assertEquals(1, reader.readBlock(2).rowCount());
            assertEquals(null, reader.readBlock(2));
        }
    }

    @Test
    void rejectsHeaderReorderingBetweenMetadataAndDataPasses(@TempDir Path directory) throws Exception {
        Path matrix = directory.resolve("samples.csv");
        Files.writeString(matrix, ",S1,S2\nv,0,1\n");
        QDelimitedMatrixSource source = new QDelimitedMatrixSource(matrix, cCommonDelimiter, "#");
        Files.writeString(matrix, ",S2,S1\nv,1,0\n");
        assertThrows(IOException.class, () -> {
            try (var reader = source.open(new int[]{1, 0})) {
                reader.readBlock(1);
            }
        });
    }

    @Test
    void rejectsChangedRowsBetweenMetadataAndDataPasses(@TempDir Path directory) throws Exception {
        Path matrix = directory.resolve("changed.csv");
        Files.writeString(matrix, ",S1,S2\nv1,0,1\nv2,1,2\n");
        QDelimitedMatrixSource source = new QDelimitedMatrixSource(matrix, cCommonDelimiter, "#");
        var originalTime = Files.getLastModifiedTime(matrix);
        Files.writeString(matrix, ",S1,S2\nv1,0,1\nv1,1,2\n");
        Files.setLastModifiedTime(matrix,
            java.nio.file.attribute.FileTime.fromMillis(originalTime.toMillis() + 5000));
        assertThrows(IOException.class, () -> {
            try (var reader = source.open(null)) {
                reader.readBlock(2);
            }
        });
    }

    @Test
    void rejectsMutationDuringAnOpenDataPass(@TempDir Path directory) throws Exception {
        Path matrix = directory.resolve("changed.csv");
        Files.writeString(matrix, ",S1,S2\nv1,0,1\nv2,1,2\n");
        QDelimitedMatrixSource source = new QDelimitedMatrixSource(matrix, cCommonDelimiter, "#");
        try (var reader = source.open(null)) {
            assertEquals(1, reader.readBlock(1).rowCount());
            Files.writeString(matrix, "v3,0,2\n", java.nio.file.StandardOpenOption.APPEND);
            assertThrows(IOException.class, () -> reader.readBlock(1));
        }
    }

    @Test
    void rejectsDuplicateSampleAndRowIdentifiers(@TempDir Path temporaryDirectory) throws Exception {
        Path duplicateSamples = temporaryDirectory.resolve("duplicate-samples.csv");
        Files.writeString(duplicateSamples, ",S1,S1\nr1,0,1\n");
        IOException sampleError = assertThrows(IOException.class,
            () -> new QDelimitedMatrixSource(duplicateSamples, cCommonDelimiter, "#"));
        assertTrue(sampleError.getMessage().contains("Duplicate sample identifier"));

        Path duplicateRows = temporaryDirectory.resolve("duplicate-rows.csv");
        Files.writeString(duplicateRows, ",S1,S2\nr1,0,1\nr1,1,0\n");
        IOException rowError = assertThrows(IOException.class,
            () -> new QDelimitedMatrixSource(duplicateRows, cCommonDelimiter, "#"));
        assertTrue(rowError.getMessage().contains("Duplicate row identifier"));
    }
}
