/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.gpu.cuda;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.util.concurrent.TimeUnit;

class CudaNativeInitializationTest {
    @Test void coldChildJvmsSharingOneTempRootNeverShareNativePaths(@TempDir Path root) throws Exception {
        List<Process> children = new ArrayList<>();
        try {
            for (int i = 0; i < 8; i++) {
                children.add(new ProcessBuilder(Path.of(System.getProperty("java.home"), "bin", "java").toString(),
                        "-Djava.io.tmpdir=" + root, "-cp", System.getProperty("java.class.path"),
                        CudaStartupProbe.class.getName()).redirectErrorStream(true).start());
            }
            var paths = new HashSet<String>();
            for (Process child : children) {
                assertTrue(child.waitFor(30, TimeUnit.SECONDS), "Child JVM timed out");
                String output = new String(child.getInputStream().readAllBytes(), java.nio.charset.StandardCharsets.UTF_8).trim();
                assertEquals(0, child.exitValue(), output);
                assertTrue(paths.add(output), "Child JVMs reused a fixed native path: " + output);
                assertEquals(root, Path.of(output).getParent().getParent());
            }
        } finally { children.forEach(p -> { if (p.isAlive()) p.destroyForcibly(); }); }
    }

    @Test void concurrentInitializationsUseDistinctCompleteLibrariesAndRestoreTemp() throws Exception {
        String original = System.getProperty("java.io.tmpdir");
        var executor = Executors.newFixedThreadPool(8);
        List<Future<Path>> futures = new ArrayList<>();
        try {
            for (int i = 0; i < 16; i++) {
                futures.add(executor.submit(() -> {
                    Path[] extracted = new Path[1];
                    CudaNativeInitialization.withPrivateTempDirectory(() -> {
                        Path p = Path.of(System.getProperty("java.io.tmpdir"));
                        assertNotEquals(Path.of(original), p);
                        assertEquals(Path.of(original).toAbsolutePath(), p.getParent());
                        try {
                            extracted[0] = p.resolve("binding.so");
                            Files.writeString(extracted[0], "complete private native resource");
                        } catch (Exception e) { throw new AssertionError(e); }
                    });
                    return extracted[0];
                }));
            }
            var paths = new HashSet<Path>();
            for (Future<Path> f : futures) {
                Path p = f.get();
                assertTrue(paths.add(p), "Fixed resource names must not share a path");
                assertEquals("complete private native resource", Files.readString(p));
            }
            assertEquals(original, System.getProperty("java.io.tmpdir"));
        } finally { executor.shutdownNow(); }
    }

    @Test void nativeLinkFailureRestoresPropertyAndRetainsExtractedEvidence() {
        String original = System.getProperty("java.io.tmpdir");
        Path[] directory = new Path[1];
        UnsatisfiedLinkError failure = new UnsatisfiedLinkError("synthetic missing CUDA runtime");
        assertSame(failure, assertThrows(UnsatisfiedLinkError.class, () ->
            CudaNativeInitialization.withPrivateTempDirectory(() -> {
                directory[0] = Path.of(System.getProperty("java.io.tmpdir"));
                throw failure;
            })));
        assertEquals(original, System.getProperty("java.io.tmpdir"));
        assertTrue(Files.isDirectory(directory[0]));
    }
}
