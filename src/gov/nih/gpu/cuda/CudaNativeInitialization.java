/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.gpu.cuda;

import gov.nih.gpu.GpuException;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.stream.Stream;
import jcuda.driver.JCudaDriver;
import jcuda.jcublas.JCublas2;
import jcuda.nvrtc.JNvrtc;
import jcuda.runtime.JCuda;

/** Keeps JCuda's fixed-name resource extraction private to this JVM. */
final class CudaNativeInitialization {
    private static boolean initialized;

    private CudaNativeInitialization() { }

    static synchronized void initialize() {
        if (initialized) return;
        withPrivateTempDirectory(() -> {
            // Initialize every binding used by this backend before restoring tmpdir.
            // JCuda 12.6 has no separate extraction-directory property.
            JCuda.setExceptionsEnabled(true);
            JCublas2.setExceptionsEnabled(true);
            JCudaDriver.setExceptionsEnabled(true);
            JNvrtc.setExceptionsEnabled(true);
            JCuda.initialize();
            JCublas2.initialize();
        });
        initialized = true;
    }

    // Package access permits extraction/failure tests without a native runtime.
    static synchronized void withPrivateTempDirectory(Runnable initializer) {
        String previous = System.getProperty("java.io.tmpdir");
        Path directory;
        try {
            directory = Files.createTempDirectory(Path.of(previous), "gpu-eqtl-cuda-");
        } catch (IOException | RuntimeException e) {
            throw new GpuException("Could not create a private CUDA native-library directory "
                    + "under java.io.tmpdir=" + previous, e);
        }
        // Retain mapped libraries until exit. Never delete a shared JCuda cache.
        directory.toFile().deleteOnExit();
        try {
            System.setProperty("java.io.tmpdir", directory.toString());
            initializer.run();
        } finally {
            if (previous == null) System.clearProperty("java.io.tmpdir");
            else System.setProperty("java.io.tmpdir", previous);
            // JCuda's packaged bindings are files directly below this directory.
            // On Windows a mapped DLL may remain until later OS cleanup.
            try (Stream<Path> files = Files.list(directory)) {
                files.forEach(p -> p.toFile().deleteOnExit());
            } catch (IOException ignored) {
                // Cleanup must not obscure the original native initialization error.
            }
        }
    }
}
