/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.*;
import gov.nih.eqtl.io.QDelimitedMatrixSource;
import gov.nih.eqtl.io.QRawMatrixCache;
import java.nio.file.Path;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class QConditionalRotationCacheTest {
    @Test void partialCacheReusesOnlyWholeAlignedScanTiles(@TempDir Path root) throws Exception {
        var config = QPooledConditionalPipelineTest.config(root);
        var source = new QDelimitedMatrixSource(Path.of(config.getGenotypeFilename()), new char[]{','}, "#");
        var model = QPooledPedigreeModelTest.model(QPooledPedigreeModelTest.data());
        try (var raw = QRawMatrixCache.openOrBuild(root.resolve("raw"), QRawMatrixCache.signature(source, null),
                source, null, 2, false)) {
            int[] rows = {0, 1, 2, 3};
            for (int omitted : new int[]{-1, 7}) {
                int[] mask = IntStream.range(0, 96).filter(i -> i != omitted).toArray();
                var geometry = model.geometry(mask);
                String[] ids = raw.indexedRowIds();
                long rowBytes = (long) Double.BYTES * mask.length;
                var partial = new QPooledConditionalRunner.CachedLocus(raw, rows, ids, mask, geometry,
                        QMissingValuePolicy.ERROR, 2, 4 * rowBytes - 1, QConditionalRowWorkers.SERIAL);
                var streaming = new QPooledConditionalRunner.CachedLocus(raw, rows, ids, mask, geometry,
                        QMissingValuePolicy.ERROR, 2, 0, QConditionalRowWorkers.SERIAL);
                var full = new QPooledConditionalRunner.CachedLocus(raw, rows, ids, mask, geometry,
                        QMissingValuePolicy.ERROR, 2, 4 * rowBytes, QConditionalRowWorkers.SERIAL);

                var first = partial.rotated(0, 2);
                var again = partial.rotated(0, 2);
                var uncached = streaming.rotated(0, 2);
                for (int i = 0; i < 2; i++) {
                    assertSame(first[i], again[i], "An aligned tile in the prefix should reuse its FP64 rows");
                    assertArrayEquals(uncached[i], first[i], 0.0);
                }
                assertNotSame(partial.rotated(2, 2)[0], partial.rotated(2, 2)[0], "Stream the suffix");
                assertNotSame(first[0], partial.rotated(0, 1)[0], "Partial-cache scalar lookups use their original shape");
                assertArrayEquals(streaming.rotated(1, 1)[0], partial.rotated(1, 1)[0], 0.0);
                assertNotSame(uncached[0], streaming.rotated(0, 2)[0]);
                assertSame(full.rotated(2, 2)[0], full.rotated(2, 1)[0], "Keep the legacy full-cache lookup behavior");
            }
        }
    }
}
