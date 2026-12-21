/*
 * Copyright 2026 Roby Joehanes
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, version 3 of the License.
 */
package gov.nih.gpu;

import gov.nih.eqtl.QeQTLAnalysis;
import gov.nih.gpu.cuda.CudaGpuBackend;
import gov.nih.gpu.cpu.CpuBackend;
import gov.nih.gpu.opencl.JoclGpuBackend;

import java.util.Arrays;
import java.util.List;

/**
 * Manual, transfer-inclusive backend comparison. This is deliberately not a
 * unit test: timings are indicative and should be repeated with representative
 * sample counts and tile sizes on the deployment machine.
 * Supply activeTraits and activeSnps to measure a partial tile in a larger
 * allocation and report the transfer payload from a separate profiled call.
 */
public final class GpuBackendBenchmark {
	private static final int WARMUP_RUNS = 3;
	private static final int MEASURED_RUNS = 9;
	private static volatile double sink;

	private GpuBackendBenchmark() { }

	public static void main(String[] arguments) {
		int[][] shapes;
		if (arguments.length == 4) {
			shapes = new int[][] { { Integer.parseInt(arguments[0]), Integer.parseInt(arguments[1]),
				Integer.parseInt(arguments[2]), Integer.parseInt(arguments[3]) } };
		} else if (arguments.length == 2) {
			shapes = new int[][] { { Integer.parseInt(arguments[0]), Integer.parseInt(arguments[1]) } };
		} else if (arguments.length == 0) {
			shapes = new int[][] { { 128, 2048 }, { 512, 1024 }, { 2048, 512 } };
		} else {
			throw new IllegalArgumentException("Usage: GpuBackendBenchmark [sampleRows tileWidth [activeTraits activeSnps]]");
		}

		for (int[] shape : shapes) {
			run(new CudaGpuBackend(), shape);
			run(new JoclGpuBackend(), shape);
			run(new CpuBackend(), shape);
		}
		if (sink == Double.NEGATIVE_INFINITY) {
			System.out.println("Unreachable result guard");
		}
	}

	private static void run(GpuBackend backend, int[] shape) {
		int rows = shape[0], width = shape[1];
		boolean profile = shape.length == 4;
		int traits = profile ? shape[2] : width;
		int snps = profile ? shape[3] : width;
		if (rows <= 1 || rows % 64 != 0 || width <= 0 || width % 16 != 0) {
			throw new IllegalArgumentException("sampleRows must be a multiple of 64 and tileWidth a multiple of 16");
		}
		if (traits <= 0 || traits > width || traits % 16 != 0 || snps <= 0 || snps > width || snps % 16 != 0)
			throw new IllegalArgumentException("Active dimensions must be positive multiples of 16 up to tileWidth");
		List<GpuDevice> devices;
		try {
			devices = new GpuRuntime(backend).getGpuDevices(true, true);
		} catch (RuntimeException | LinkageError e) {
			System.out.println(backend.getName() + ": unavailable (" + e.getMessage() + ")");
			return;
		}
		if (devices.isEmpty()) {
			System.out.println(backend.getName() + ": no FP64 device");
			return;
		}

		int blockSize = 16;
		double[] inputA = new double[Math.multiplyExact(width, rows)];
		double[] inputB = new double[Math.multiplyExact(rows, width)];
		for (int i = 0; i < inputA.length; i++) inputA[i] = ((i * 17L) % 101 - 50) / 51.0;
		for (int i = 0; i < inputB.length; i++) inputB[i] = ((i * 31L) % 97 - 48) / 49.0;
		String line = System.lineSeparator();
		String source = "#define BLOCK_SIZE 16" + line + "#define DATATYPE double" + line
			+ "#if defined(cl_khr_fp64)" + line + "#pragma OPENCL EXTENSION cl_khr_fp64 : enable" + line
			+ "#elif defined(cl_amd_fp64)" + line + "#pragma OPENCL EXTENSION cl_amd_fp64 : enable" + line
			+ "#endif" + line + "#define N_MIN_1 " + (rows - 1) + line + QeQTLAnalysis.eqtlReal;
		long localBytes = (long) (blockSize + 1) * (4L * blockSize) * Double.BYTES;
		long[] global = { snps, traits };
		long[] local = { blockSize, blockSize };
		long[] samples = new long[MEASURED_RUNS];
		String detail = "";
		try (GpuContext context = devices.get(0).openContext()) {
			context.compileKernel(source, "eqtlReal");
			for (int i = 0; i < WARMUP_RUNS; i++) {
				double[] result = execute(context, inputA, inputB, rows, width, localBytes, global, local);
				sink += result[sampleIndex(i, traits, snps, width)];
			}
			for (int i = 0; i < samples.length; i++) {
				long start = System.nanoTime();
				double[] result = execute(context, inputA, inputB, rows, width, localBytes, global, local);
				samples[i] = System.nanoTime() - start;
				sink += result[sampleIndex(i, traits, snps, width)];
			}
			if (profile) {
				context.setProfilingEnabled(true);
				double[] result = execute(context, inputA, inputB, rows, width, localBytes, global, local);
				for (int trait : new int[] { 0, traits - 1 }) {
					for (int snp : new int[] { 0, snps - 1 }) {
						double expected = 0;
						for (int k = 0; k < rows; k++)
							expected += inputA[trait * rows + k] * inputB[k * width + snp];
						double actual = result[trait * width + snp];
						if (!Double.isFinite(actual) || Math.abs(expected / (rows - 1) - actual) > 1e-11)
							throw new AssertionError("FP64 mismatch at trait " + trait + ", SNP " + snp);
					}
				}
				GpuExecutionMetrics metrics = context.getLastExecutionMetrics();
				detail = ", active=" + traits + "x" + snps + ", upload=" + metrics.uploadedBytes()
					+ " bytes, download=" + metrics.downloadedBytes() + " bytes";
			}
		}
		Arrays.sort(samples);
		System.out.printf("%s on %s, rows=%d, tile=%dx%d%s: median %.3f ms, best %.3f ms (including copies)%n",
			backend.getName(), devices.get(0).getName(), rows, width, width, detail,
			samples[samples.length / 2] / 1e6, samples[0] / 1e6);
	}

	private static int sampleIndex(int iteration, int traits, int snps, int width) {
		int active = (iteration * 7919) % (traits * snps);
		return active / snps * width + active % snps;
	}

	private static double[] execute(GpuContext context, double[] inputA, double[] inputB,
			int rows, int width, long localBytes, long[] global, long[] local) {
		return context.executeDoubleKernel(inputA, inputB, Math.multiplyExact(width, width), localBytes,
			rows, width, global, local);
	}
}
