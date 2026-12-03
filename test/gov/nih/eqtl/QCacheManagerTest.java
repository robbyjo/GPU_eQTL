/* Copyright 2026 Roby Joehanes; GNU GPL version 3.0. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.nio.file.attribute.FileTime;
import java.nio.channels.FileChannel;
import java.nio.channels.FileLock;
import java.time.Instant;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class QCacheManagerTest {
    @Test
    void respectsRotationBuilderKeyLockForRawIndexAndTemporaryFiles(@TempDir Path root) throws Exception {
        String key = "a".repeat(64);
        String raw = "dataset.vcf-" + key + ".qraw";
        var artifacts = java.util.List.of(raw, raw + ".idx", raw + "123.partial", raw + ".idx456.partial");
        for (String name : artifacts) {
            Path file = Files.writeString(root.resolve(name), name);
            Files.setLastModifiedTime(file, FileTime.from(Instant.EPOCH));
        }
        try (FileChannel channel = FileChannel.open(root.resolve(key + ".lock"),
                 StandardOpenOption.CREATE_NEW, StandardOpenOption.WRITE);
             FileLock lock = channel.lock()) {
            var result = QCacheManager.run(new QCacheManager.Options(root, null, true, true, 1));
            assertEquals(4, result.locked());
            assertEquals(0, result.moved());
            for (String name : artifacts) assertEquals(name, Files.readString(root.resolve(name)));
        }
        assertEquals(4, QCacheManager.run(new QCacheManager.Options(root, null, true, true, 1)).moved());
    }

    @Test
    void rejectsReportCollisionBeforeMovingAnyCache(@TempDir Path root) throws Exception {
        Path manifest = root.resolve("manifest.properties");
        Files.writeString(manifest, "signature=analysis");
        Path stale = Files.writeString(root.resolve("input.qcache"), "cache");
        Files.setLastModifiedTime(stale, FileTime.from(Instant.EPOCH));
        org.junit.jupiter.api.Assertions.assertThrows(java.io.IOException.class,
            () -> QCacheManager.run(new QCacheManager.Options(root, manifest, true, true, 1)));
        assertEquals("signature=analysis", Files.readString(manifest));
        assertTrue(Files.exists(stale));
    }

    @Test
    void preservesCompletedAndInterruptedPartsInsideCacheRoot(@TempDir Path root) throws Exception {
        Path checkpoint = Files.createDirectory(root.resolve("checkpoint"));
        Path committed = checkpoint.resolve("block-00000000.part");
        Path interrupted = checkpoint.resolve("block-00000001.partial");
        Path scratch = root.resolve("matrix.qcache123456789.partial");
        for (Path path : java.util.List.of(committed, interrupted, scratch)) {
            Files.writeString(path, "preserved bytes");
            Files.setLastModifiedTime(path, FileTime.from(Instant.EPOCH));
        }
        var result = QCacheManager.run(new QCacheManager.Options(root, null, true, true, 1));
        assertEquals(1, result.moved());
        assertTrue(Files.exists(committed));
        assertTrue(Files.exists(interrupted));
        assertFalse(Files.exists(scratch));
    }

    @Test
    void inventoriesAndRecoverablyPrunesOnlyUnlockedKnownArtifacts(@TempDir Path root)
        throws Exception {
        Path stale = root.resolve("matrix.qcache");
        Path locked = root.resolve("raw.qraw");
        Path lock = root.resolve("raw.qraw.lock");
        Path unrelated = root.resolve("notes.txt");
        Files.writeString(stale, "prepared-cache");
        Files.writeString(locked, "raw-cache");
        Files.writeString(lock, "active");
        Files.writeString(unrelated, "keep me");
        FileTime old = FileTime.from(Instant.now().minusSeconds(10L * 24 * 60 * 60));
        Files.setLastModifiedTime(stale, old);
        Files.setLastModifiedTime(locked, old);
        Files.setLastModifiedTime(unrelated, old);

		Path dryReport = root.resolve("dry.tsv");
		Path applyReport = root.resolve("apply.tsv");
		try (FileChannel channel = FileChannel.open(lock, StandardOpenOption.WRITE);
			FileLock active = channel.lock()) {
			QCacheManager.Summary dry = QCacheManager.run(new QCacheManager.Options(
				root, dryReport, true, false, 5));
			assertEquals(2, dry.candidates());
			assertEquals(1, dry.locked());
			assertEquals(0, dry.moved());
			assertTrue(Files.exists(stale));
			assertTrue(Files.readString(dryReport).contains("would-move-to-trash"));

			QCacheManager.Summary applied = QCacheManager.run(new QCacheManager.Options(
				root, applyReport, true, true, 5));
			assertEquals(1, applied.moved());
		}
		assertFalse(Files.exists(stale));
		assertTrue(Files.exists(locked));
		assertTrue(Files.exists(unrelated));
        try (var trash = Files.walk(root.resolve(".trash"))) {
            assertTrue(trash.anyMatch(path -> path.getFileName().toString().equals("matrix.qcache")));
        }
        assertTrue(Files.readString(applyReport).contains("moved-to-trash"));
    }
}
