/* Copyright 2026 Roby Joehanes; GNU GPL version 3.0. */
package gov.nih.gpu.cpu;

import gov.nih.gpu.GpuContext;
import gov.nih.gpu.GpuDevice;
import gov.nih.gpu.GpuException;
import gov.nih.gpu.SpectralLinearAlgebra;

import org.junit.jupiter.api.Assumptions;
import org.junit.jupiter.api.Test;

import java.util.Locale;
import java.nio.file.Path;
import java.nio.charset.StandardCharsets;
import java.util.concurrent.TimeUnit;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

class CpuBackendTest {
	@Test
	void javaMatrixPanelsPreserveScalarOrderStridesAndInactiveRows() {
		int rows = 7, columns = 73, shared = 69, leftStride = 71, rightStride = 77;
		double[] left = new double[rows * leftStride], right = new double[shared * rightStride];
		float[] left32 = new float[left.length], right32 = new float[right.length];
		for (int i = 0; i < left.length; i++) {
			left[i] = (i % 97 - 47) / 67.0;
			left32[i] = (float) left[i];
		}
		for (int i = 0; i < right.length; i++) {
			right[i] = (i % 41 - 19) / 31.0;
			right32[i] = (float) right[i];
		}
		JavaMatrixEngine engine = new JavaMatrixEngine();
		for (int stride : new int[] { columns, columns + 3 }) {
			double[] expected = new double[(rows + 1) * stride];
			float[] expected32 = new float[expected.length];
			java.util.Arrays.fill(expected, -5);
			java.util.Arrays.fill(expected32, -5);
			double[] actual = expected.clone();
			float[] actual32 = expected32.clone();
			for (int row = 0; row < rows; row++) {
				for (int col = 0; col < columns; col++) {
					double sum = 0;
					float sum32 = 0;
					for (int k = 0; k < shared; k++) {
						sum += (0.7 * left[row * leftStride + k]) * right[k * rightStride + col];
						sum32 += (0.7f * left32[row * leftStride + k]) * right32[k * rightStride + col];
					}
					expected[row * stride + col] = sum;
					expected32[row * stride + col] = sum32;
				}
			}
			engine.multiplyDouble(left, right, actual, rows, columns, shared, leftStride, rightStride, stride, 0.7, 0);
			engine.multiplyFloat(left32, right32, actual32, rows, columns, shared, leftStride, rightStride, stride, 0.7f, 0);
			assertArrayEquals(expected, actual);
			assertArrayEquals(expected32, actual32);
		}
	}

	@Test
	void bundledOneMklLoadsWhenProfileIsEnabled() {
		Assumptions.assumeTrue(Boolean.getBoolean("eqtl.test.mkl"),
			"The current Maven profile does not bundle oneMKL");
		String previous = System.getProperty(CpuBackend.BLAS_PROPERTY);
		try {
			System.setProperty(CpuBackend.BLAS_PROPERTY, "mkl");
			GpuDevice device = new CpuBackend().discoverGpuDevices().get(0);
			try (GpuContext ignored = device.openContext()) {
				assertTrue(device.getComputeApiVersion().contains("Math Kernel Library"));
			}
		} finally {
			restoreProperty(CpuBackend.BLAS_PROPERTY, previous);
		}
	}

	@Test
	void bundledOpenBlasLoadsOnSupportedDesktopPlatform() {
		Assumptions.assumeTrue(bundledPlatform(), "No bundled OpenBLAS classifier for this platform");
		String previous = System.getProperty(CpuBackend.BLAS_PROPERTY);
		try {
			System.setProperty(CpuBackend.BLAS_PROPERTY, "openblas");
			GpuDevice device = new CpuBackend().discoverGpuDevices().get(0);
			try (GpuContext ignored = device.openContext()) {
				assertTrue(device.getComputeApiVersion().startsWith("OpenBLAS 0.3.34"));
			}
		} finally {
			restoreProperty(CpuBackend.BLAS_PROPERTY, previous);
		}
	}

	@Test
	void openBlasGemmAndThreadControlUseOneNativeLibrary() throws Exception {
		Assumptions.assumeTrue(bundledPlatform(), "No bundled OpenBLAS classifier for this platform");
		String java = Path.of(System.getProperty("java.home"), "bin",
			System.getProperty("os.name").startsWith("Windows") ? "java.exe" : "java").toString();
		ProcessBuilder builder = new ProcessBuilder(java, "-XX:ActiveProcessorCount=2",
			"-Xmx128m", "-cp", System.getProperty("java.class.path"),
			OpenBlasThreadProbe.class.getName()).redirectErrorStream(true);
		builder.environment().put("OPENBLAS_NUM_THREADS", "1");
		Process process = builder.start();
		try {
			assertTrue(process.waitFor(60, TimeUnit.SECONDS), "Isolated OpenBLAS probe timed out");
			String output = new String(process.getInputStream().readAllBytes(), StandardCharsets.UTF_8);
			assertEquals(0, process.exitValue(), output);
			assertTrue(output.contains("Single OpenBLAS library verified"), output);
		} finally {
			if (process.isAlive()) process.destroyForcibly();
		}
	}

	/** A fresh JVM keeps previously loaded test backends from masking duplicate libraries. */
	public static final class OpenBlasThreadProbe {
		public static void main(String[] args) {
			OpenBlasMatrixEngine engine = new OpenBlasMatrixEngine(2);
			var libraries = org.bytedeco.javacpp.Loader.getLoadedLibraries();
			if (!libraries.containsKey("jniopenblas_nolapack") || libraries.containsKey("jniopenblas"))
				throw new AssertionError("GEMM/thread control loaded different OpenBLAS libraries: "
					+ libraries.keySet().stream().filter(name -> name.contains("openblas")).toList());
			if (!engine.description().contains("requested 2 BLAS threads"))
				throw new AssertionError("Description must distinguish requested threads: " + engine.description());
			double[] left = {1, 2, 3, 4, 5, 6};
			double[] right = {2, 1, 0, 3, 4, -1};
			double[] product = new double[4];
			engine.multiplyDouble(left, right, product, 2, 2, 3, 3, 2, 2, 1, 0);
			double[] expected = {14, 4, 32, 13};
			for (int i = 0; i < product.length; i++)
				if (!Double.isFinite(product[i]) || Math.abs(product[i] - expected[i]) > 1e-12)
					throw new AssertionError("FP64 product " + i + ": " + product[i]);
			System.out.println("Single OpenBLAS library verified; " + engine.description());
		}
	}

	@Test
	void javaFallbackCanBeSelectedWithoutNativeLoading() {
		String previous = System.getProperty(CpuBackend.BLAS_PROPERTY);
		try {
			System.setProperty(CpuBackend.BLAS_PROPERTY, "java");
			GpuDevice device = new CpuBackend().discoverGpuDevices().get(0);
			try (GpuContext ignored = device.openContext()) {
				assertTrue(device.getComputeApiVersion().startsWith("portable Java"));
			}
		} finally {
			restoreProperty(CpuBackend.BLAS_PROPERTY, previous);
		}
	}

	@Test
	void spectralAndMatrixEnginesRespectTheSameJavaSelection() {
		String previous = System.getProperty(CpuBackend.BLAS_PROPERTY);
		try {
			System.setProperty(CpuBackend.BLAS_PROPERTY, "  JaVA ");
			GpuDevice device = new CpuBackend().discoverGpuDevices().get(0);
			try (GpuContext ignored = device.openContext(); var algebra = SpectralLinearAlgebra.open()) {
				assertTrue(device.getComputeApiVersion().startsWith("portable Java"));
				assertEquals("portable-spectral-fp64", algebra.identity());
			}
		} finally {
			restoreProperty(CpuBackend.BLAS_PROPERTY, previous);
		}
	}

	@Test
	void spectralAutoRejectsInvalidThreadCountsInsteadOfChangingEngine() {
		String previous = System.getProperty(CpuBackend.BLAS_PROPERTY);
		String threads = System.getProperty(CpuBackend.THREADS_PROPERTY);
		try {
			System.setProperty(CpuBackend.BLAS_PROPERTY, "auto");
			System.clearProperty(CpuBackend.THREADS_PROPERTY);
			assertEquals(1, CpuBackend.requestedThreadCount(1));
			assertEquals(7, CpuBackend.requestedThreadCount(7));
			System.setProperty(CpuBackend.THREADS_PROPERTY, " 010 ");
			assertEquals(10, CpuBackend.requestedThreadCount(1));
			for (String invalid : new String[] { "0", "-1", "two" }) {
				System.setProperty(CpuBackend.THREADS_PROPERTY, invalid);
				GpuException failure = assertThrows(GpuException.class, () -> {
					try (var ignored = SpectralLinearAlgebra.open()) { }
				});
				assertTrue(failure.getMessage().contains(CpuBackend.THREADS_PROPERTY));
			}
		} finally {
			restoreProperty(CpuBackend.THREADS_PROPERTY, threads);
			restoreProperty(CpuBackend.BLAS_PROPERTY, previous);
		}
	}

	private static boolean bundledPlatform() {
		String os = System.getProperty("os.name", "").toLowerCase(Locale.ROOT);
		String arch = System.getProperty("os.arch", "").toLowerCase(Locale.ROOT);
		boolean x64 = arch.equals("amd64") || arch.equals("x86_64");
		boolean arm64 = arch.equals("aarch64") || arch.equals("arm64");
		return (os.contains("windows") && x64)
			|| ((os.contains("linux") || os.contains("mac")) && (x64 || arm64));
	}

	private static void restoreProperty(String name, String value) {
		if (value == null) System.clearProperty(name);
		else System.setProperty(name, value);
	}
}
