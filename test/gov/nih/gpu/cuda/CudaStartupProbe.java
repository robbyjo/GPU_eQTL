/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.gpu.cuda;

import java.nio.file.Files;
import java.nio.file.Path;
import gov.nih.gpu.GpuContext;

/** Child JVM probe; --cuda additionally requires a real FP64 CUDA device. */
public final class CudaStartupProbe {
    private CudaStartupProbe() { }

    public static void main(String[] args) throws Exception {
        String original = System.getProperty("java.io.tmpdir");
        if (args.length == 1 && "--cuda".equals(args[0])) {
            var devices = new CudaGpuBackend().discoverGpuDevices();
            if (devices.isEmpty() || !devices.get(0).supportsDoublePrecision())
                throw new AssertionError("FP64 CUDA device required");
            try (GpuContext context = devices.get(0).openContext()) {
                context.compileKernel("#define DATATYPE double\n#define N_MIN_1 1\n", "eqtlReal");
                double[] product = context.executeDoubleKernel(new double[]{1, 2, 3, 4},
                        new double[]{5, 6, 7, 8}, 4, 0, 2, 2,
                        new long[]{2, 2}, new long[]{1, 1});
                double[] expected = {19, 22, 43, 50};
                for (int i = 0; i < 4; i++)
                    if (Math.abs(product[i] - expected[i]) > 1e-12)
                        throw new AssertionError("FP64 scalar mismatch at " + i);
            }
            if (!original.equals(System.getProperty("java.io.tmpdir")))
                throw new AssertionError("Temporary-directory property was not restored");
            System.out.println("CUDA_FP64_PASS " + devices.get(0).getName());
            return;
        }
        Path[] library = new Path[1];
        CudaNativeInitialization.withPrivateTempDirectory(() -> {
            try {
                library[0] = Path.of(System.getProperty("java.io.tmpdir")).resolve("binding.so");
                Files.writeString(library[0], "complete");
                Thread.sleep(200); // Overlap independent JVM extraction windows.
                if (!Files.readString(library[0]).equals("complete"))
                    throw new AssertionError("Concurrent extraction changed a library");
            } catch (Exception e) { throw new AssertionError(e); }
        });
        if (!original.equals(System.getProperty("java.io.tmpdir")))
            throw new AssertionError("Temporary-directory property was not restored");
        System.out.println(library[0]);
    }
}
