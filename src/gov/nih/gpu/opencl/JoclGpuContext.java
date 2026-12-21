/*
 * Copyright 2026 Roby Joehanes
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, version 3 of the License.
 */
package gov.nih.gpu.opencl;

import gov.nih.gpu.GpuContext;
import gov.nih.gpu.NativeBuffer;
import gov.nih.gpu.GpuDevice;
import gov.nih.gpu.GpuExecutionMetrics;
import gov.nih.gpu.GpuException;
import gov.nih.gpu.GpuPatternStatisticsPlan;
import gov.nih.gpu.GpuPatternStatisticsResult;
import gov.nih.gpu.GpuPatternStatisticsSupport;
import gov.nih.gpu.GpuPrecision;
import gov.nih.gpu.GpuMatrixTile;
import gov.nih.gpu.GpuResource;

import org.jocl.Pointer;
import org.jocl.Sizeof;
import org.jocl.cl_command_queue;
import org.jocl.cl_context;
import org.jocl.cl_context_properties;
import org.jocl.cl_kernel;
import org.jocl.cl_mem;
import org.jocl.cl_program;

import java.nio.charset.StandardCharsets;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import static org.jocl.CL.CL_MEM_READ_ONLY;
import static org.jocl.CL.CL_MEM_READ_WRITE;
import static org.jocl.CL.CL_MEM_WRITE_ONLY;
import static org.jocl.CL.CL_PROGRAM_BUILD_LOG;
import static org.jocl.CL.CL_TRUE;
import static org.jocl.CL.CL_CONTEXT_PLATFORM;
import static org.jocl.CL.clBuildProgram;
import static org.jocl.CL.clCreateBuffer;
import static org.jocl.CL.clCreateCommandQueue;
import static org.jocl.CL.clCreateContext;
import static org.jocl.CL.clCreateKernel;
import static org.jocl.CL.clCreateProgramWithSource;
import static org.jocl.CL.clEnqueueNDRangeKernel;
import static org.jocl.CL.clEnqueueReadBuffer;
import static org.jocl.CL.clEnqueueReadBufferRect;
import static org.jocl.CL.clEnqueueWriteBuffer;
import static org.jocl.CL.clEnqueueWriteBufferRect;
import static org.jocl.CL.clFinish;
import static org.jocl.CL.clGetProgramBuildInfo;
import static org.jocl.CL.clReleaseCommandQueue;
import static org.jocl.CL.clReleaseContext;
import static org.jocl.CL.clReleaseKernel;
import static org.jocl.CL.clReleaseMemObject;
import static org.jocl.CL.clReleaseProgram;
import static org.jocl.CL.clSetKernelArg;

/** JOCL implementation with reusable device buffers for repeated matrix blocks. */
final class JoclGpuContext implements GpuContext {
	private static final Pattern DATA_TYPE = Pattern.compile(
		"(?m)^\\s*#define\\s+DATATYPE\\s+(float|double)\\s*$");
	private static final Pattern BLOCK_SIZE = Pattern.compile(
		"(?m)^\\s*#define\\s+BLOCK_SIZE\\s+(\\d+)\\s*$");
	private int blockSize;
	private final JoclGpuDevice device;
	private cl_context context;
	private cl_command_queue queue;
	private cl_program program;
	private cl_kernel kernel;
	private final DeviceBuffer inputABuffer = new DeviceBuffer(CL_MEM_READ_ONLY);
	private final DeviceBuffer inputBBuffer = new DeviceBuffer(CL_MEM_READ_ONLY);
	private final DeviceBuffer outputBuffer = new DeviceBuffer(CL_MEM_READ_WRITE);
	private cl_program patternProgram;
	private cl_kernel patternFinalizeKernel;
	private final DeviceBuffer patternUpperBuffer = new DeviceBuffer(CL_MEM_READ_ONLY);
	private final DeviceBuffer patternSumsBuffer = new DeviceBuffer(CL_MEM_READ_ONLY);
	private final DeviceBuffer patternObservedBuffer = new DeviceBuffer(CL_MEM_READ_ONLY);
	private final DeviceBuffer patternCompactBuffer = new DeviceBuffer(CL_MEM_WRITE_ONLY);
	private cl_program residualProgram;
	private cl_kernel residualCoefficientKernel;
	private cl_kernel residualApplyKernel;
	private final DeviceBuffer residualValuesBuffer = new DeviceBuffer(CL_MEM_READ_WRITE);
	private final DeviceBuffer residualQBuffer = new DeviceBuffer(CL_MEM_READ_ONLY);
	private final DeviceBuffer residualCoefficientsBuffer = new DeviceBuffer(CL_MEM_READ_WRITE);
	private Object residualProjectionSource;
	private GpuPrecision residualPrecision;
	private int residualProjectionSamples;
	private int residualProjectionRank;
	private GpuPrecision precision = GpuPrecision.FP64;
	private boolean profilingEnabled;
	private GpuExecutionMetrics lastExecutionMetrics = GpuExecutionMetrics.EMPTY;
	private boolean closed;

	JoclGpuContext(JoclGpuDevice device) {
		this.device = device;
		cl_context_properties properties = new cl_context_properties();
		properties.addProperty(CL_CONTEXT_PLATFORM, device.platformId());
		int[] status = new int[1];
		context = clCreateContext(properties, 1, new org.jocl.cl_device_id[] { device.deviceId() }, null, null, status);
		JoclGpuBackend.check(status[0], "clCreateContext");
		queue = clCreateCommandQueue(context, device.deviceId(), 0, status);
		if (status[0] != org.jocl.CL.CL_SUCCESS) {
			clReleaseContext(context);
			context = null;
			JoclGpuBackend.check(status[0], "clCreateCommandQueue");
		}
	}

	@Override
	public GpuDevice getDevice() {
		return device;
	}

	@Override
	public synchronized void setProfilingEnabled(boolean enabled) {
		profilingEnabled = enabled;
		lastExecutionMetrics = GpuExecutionMetrics.EMPTY;
	}

	@Override
	public synchronized GpuExecutionMetrics getLastExecutionMetrics() {
		return lastExecutionMetrics;
	}

	@Override
	public synchronized void compileKernel(String source, String kernelName) {
		compileKernel(source, kernelName, GpuPrecision.FP64);
	}

	@Override
	public synchronized void compileKernel(String source, String kernelName, GpuPrecision precision) {
		ensureOpen();
		if (precision == null)
			throw new IllegalArgumentException("precision must not be null");
		if (source == null)
			throw new IllegalArgumentException("Kernel source must not be null");
		Matcher dataType = DATA_TYPE.matcher(source);
		String expectedType = precision == GpuPrecision.FP32 ? "float" : "double";
		if (!dataType.find() || !expectedType.equals(dataType.group(1)))
			throw new GpuException("Kernel DATATYPE does not match " + precision.optionName());
		releaseProgramAndKernel();
		int[] status = new int[1];
		program = clCreateProgramWithSource(context, 1, new String[] { source }, null, status);
		JoclGpuBackend.check(status[0], "clCreateProgramWithSource");
		status[0] = clBuildProgram(program, 1, new org.jocl.cl_device_id[] { device.deviceId() }, null, null, null);
		if (status[0] != org.jocl.CL.CL_SUCCESS) {
			String buildLog = getBuildLog(program);
			int buildStatus = status[0];
			releaseProgramAndKernel();
			throw new GpuException("OpenCL kernel build failed on " + device.getName() + ": "
				+ org.jocl.CL.stringFor_errorCode(buildStatus) + " (" + buildStatus + ")\n" + buildLog);
		}
		kernel = clCreateKernel(program, kernelName, status);
		JoclGpuBackend.check(status[0], "clCreateKernel");
		this.precision = precision;
		Matcher block = BLOCK_SIZE.matcher(source);
		blockSize = block.find() ? Integer.parseInt(block.group(1)) : 0;
	}

	@Override
	public synchronized double[] executeDoubleKernel(
		double[] inputA,
		double[] inputB,
		int outputElements,
		long localMemoryBytes,
		int widthA,
		int widthB,
		long[] globalWorkSize,
		long[] localWorkSize) {

		ensureOpen();
		if (kernel == null) {
			throw new GpuException("No GPU kernel has been compiled for " + device.getName());
		}
		if (precision != GpuPrecision.FP64)
			throw new GpuException("The OpenCL kernel was compiled for " + precision.optionName());
		GpuMatrixTile tile = GpuMatrixTile.checked(inputA == null ? 0 : inputA.length,
			inputB == null ? 0 : inputB.length, outputElements, widthA, widthB,
			globalWorkSize, localWorkSize, precision);
		validateWorkGroup(tile, localWorkSize, localMemoryBytes);
		long phaseStart = profilingEnabled ? System.nanoTime() : 0;
		inputABuffer.ensureCapacity(tile.inputABytes());
		inputBBuffer.ensureCapacity(tile.pitchBytes() * widthA);
		outputBuffer.ensureCapacity(tile.pitchBytes() * tile.rows());
		double[] output = new double[outputElements];
		long setupNanos = elapsed(phaseStart);

		phaseStart = profilingEnabled ? System.nanoTime() : 0;
		JoclGpuBackend.check(clEnqueueWriteBuffer(queue, inputABuffer.handle(), CL_TRUE, 0, tile.inputABytes(),
			Pointer.to(inputA), 0, null, null), "clEnqueueWriteBuffer(inputA)");
		writeInputB(Pointer.to(inputB), tile);
		long uploadNanos = elapsed(phaseStart);

		phaseStart = profilingEnabled ? System.nanoTime() : 0;
		JoclGpuBackend.check(clSetKernelArg(kernel, 0, Sizeof.cl_mem, Pointer.to(outputBuffer.handle())), "clSetKernelArg(0)");
		JoclGpuBackend.check(clSetKernelArg(kernel, 1, Sizeof.cl_mem, Pointer.to(inputABuffer.handle())), "clSetKernelArg(1)");
		JoclGpuBackend.check(clSetKernelArg(kernel, 2, Sizeof.cl_mem, Pointer.to(inputBBuffer.handle())), "clSetKernelArg(2)");
		JoclGpuBackend.check(clSetKernelArg(kernel, 3, localMemoryBytes, null), "clSetKernelArg(3)");
		JoclGpuBackend.check(clSetKernelArg(kernel, 4, localMemoryBytes, null), "clSetKernelArg(4)");
		JoclGpuBackend.check(clSetKernelArg(kernel, 5, Sizeof.cl_int, Pointer.to(new int[] { widthA })), "clSetKernelArg(5)");
		JoclGpuBackend.check(clSetKernelArg(kernel, 6, Sizeof.cl_int, Pointer.to(new int[] { widthB })), "clSetKernelArg(6)");
		JoclGpuBackend.check(clEnqueueNDRangeKernel(queue, kernel, 2, null, globalWorkSize, localWorkSize,
			0, null, null), "clEnqueueNDRangeKernel");
		JoclGpuBackend.check(clFinish(queue), "clFinish");
		long computeNanos = elapsed(phaseStart);

		phaseStart = profilingEnabled ? System.nanoTime() : 0;
		readOutput(Pointer.to(output), tile);
		long downloadNanos = elapsed(phaseStart);
		lastExecutionMetrics = profilingEnabled
			? new GpuExecutionMetrics(setupNanos, uploadNanos, computeNanos, downloadNanos,
				tile.uploadedBytes(), tile.downloadedBytes())
			: GpuExecutionMetrics.EMPTY;
		return output;
	}

	@Override
	public synchronized float[] executeFloatKernel(
		float[] inputA,
		float[] inputB,
		int outputElements,
		long localMemoryBytes,
		int widthA,
		int widthB,
		long[] globalWorkSize,
		long[] localWorkSize) {

		ensureOpen();
		if (kernel == null)
			throw new GpuException("No GPU kernel has been compiled for " + device.getName());
		if (precision != GpuPrecision.FP32)
			throw new GpuException("The OpenCL kernel was compiled for " + precision.optionName());
		GpuMatrixTile tile = GpuMatrixTile.checked(inputA == null ? 0 : inputA.length,
			inputB == null ? 0 : inputB.length, outputElements, widthA, widthB,
			globalWorkSize, localWorkSize, precision);
		validateWorkGroup(tile, localWorkSize, localMemoryBytes);
		long phaseStart = profilingEnabled ? System.nanoTime() : 0;
		inputABuffer.ensureCapacity(tile.inputABytes());
		inputBBuffer.ensureCapacity(tile.pitchBytes() * widthA);
		outputBuffer.ensureCapacity(tile.pitchBytes() * tile.rows());
		float[] output = new float[outputElements];
		long setupNanos = elapsed(phaseStart);

		phaseStart = profilingEnabled ? System.nanoTime() : 0;
		JoclGpuBackend.check(clEnqueueWriteBuffer(queue, inputABuffer.handle(), CL_TRUE, 0, tile.inputABytes(),
			Pointer.to(inputA), 0, null, null), "clEnqueueWriteBuffer(inputA)");
		writeInputB(Pointer.to(inputB), tile);
		long uploadNanos = elapsed(phaseStart);

		phaseStart = profilingEnabled ? System.nanoTime() : 0;
		JoclGpuBackend.check(clSetKernelArg(kernel, 0, Sizeof.cl_mem, Pointer.to(outputBuffer.handle())), "clSetKernelArg(0)");
		JoclGpuBackend.check(clSetKernelArg(kernel, 1, Sizeof.cl_mem, Pointer.to(inputABuffer.handle())), "clSetKernelArg(1)");
		JoclGpuBackend.check(clSetKernelArg(kernel, 2, Sizeof.cl_mem, Pointer.to(inputBBuffer.handle())), "clSetKernelArg(2)");
		JoclGpuBackend.check(clSetKernelArg(kernel, 3, localMemoryBytes, null), "clSetKernelArg(3)");
		JoclGpuBackend.check(clSetKernelArg(kernel, 4, localMemoryBytes, null), "clSetKernelArg(4)");
		JoclGpuBackend.check(clSetKernelArg(kernel, 5, Sizeof.cl_int, Pointer.to(new int[] { widthA })), "clSetKernelArg(5)");
		JoclGpuBackend.check(clSetKernelArg(kernel, 6, Sizeof.cl_int, Pointer.to(new int[] { widthB })), "clSetKernelArg(6)");
		JoclGpuBackend.check(clEnqueueNDRangeKernel(queue, kernel, 2, null, globalWorkSize, localWorkSize,
			0, null, null), "clEnqueueNDRangeKernel");
		JoclGpuBackend.check(clFinish(queue), "clFinish");
		long computeNanos = elapsed(phaseStart);

		phaseStart = profilingEnabled ? System.nanoTime() : 0;
		readOutput(Pointer.to(output), tile);
		long downloadNanos = elapsed(phaseStart);
		lastExecutionMetrics = profilingEnabled
			? new GpuExecutionMetrics(setupNanos, uploadNanos, computeNanos, downloadNanos,
				tile.uploadedBytes(), tile.downloadedBytes())
			: GpuExecutionMetrics.EMPTY;
		return output;
	}

	private void validateWorkGroup(GpuMatrixTile tile, long[] local, long localBytes) {
		// The production kernels unroll four BLOCK_SIZE-wide panels per iteration.
		if (blockSize > 0 && (local[0] != blockSize || local[1] != blockSize
				|| tile.columns() % blockSize != 0 || tile.rows() % blockSize != 0
				|| tile.shared() % (4L * blockSize) != 0
				|| localBytes < (4L * blockSize + 1) * blockSize * precision.bytes()))
			throw new IllegalArgumentException("OpenCL work dimensions or local storage do not match BLOCK_SIZE");
	}

	private void writeInputB(Pointer source, GpuMatrixTile tile) {
		long pitch = tile.pitchBytes();
		if (tile.fullWidth()) {
			JoclGpuBackend.check(clEnqueueWriteBuffer(queue, inputBBuffer.handle(), CL_TRUE, 0,
				pitch * tile.shared(), source, 0, null, null), "clEnqueueWriteBuffer(inputB)");
		} else if (device.getComputeApiVersion().startsWith("OpenCL 1.0")) {
			// Rectangular transfers were introduced in OpenCL 1.1.
			for (int row = 0; row < tile.shared(); row++)
				JoclGpuBackend.check(clEnqueueWriteBuffer(queue, inputBBuffer.handle(), CL_TRUE,
					pitch * row, tile.rowBytes(), source.withByteOffset(pitch * row),
					0, null, null), "clEnqueueWriteBuffer(inputB row)");
		} else {
			long[] origin = {0, 0, 0};
			long[] region = {tile.rowBytes(), tile.shared(), 1};
			JoclGpuBackend.check(clEnqueueWriteBufferRect(queue, inputBBuffer.handle(), CL_TRUE,
				origin, origin, region, pitch, 0, pitch, 0, source,
				0, null, null), "clEnqueueWriteBufferRect(inputB)");
		}
	}

	private void readOutput(Pointer destination, GpuMatrixTile tile) {
		long pitch = tile.pitchBytes();
		if (tile.fullWidth()) {
			JoclGpuBackend.check(clEnqueueReadBuffer(queue, outputBuffer.handle(), CL_TRUE, 0,
				tile.downloadedBytes(), destination, 0, null, null), "clEnqueueReadBuffer");
		} else if (device.getComputeApiVersion().startsWith("OpenCL 1.0")) {
			for (int row = 0; row < tile.rows(); row++)
				JoclGpuBackend.check(clEnqueueReadBuffer(queue, outputBuffer.handle(), CL_TRUE,
					pitch * row, tile.rowBytes(), destination.withByteOffset(pitch * row),
					0, null, null), "clEnqueueReadBuffer(row)");
		} else {
			long[] origin = {0, 0, 0};
			long[] region = {tile.rowBytes(), tile.rows(), 1};
			JoclGpuBackend.check(clEnqueueReadBufferRect(queue, outputBuffer.handle(), CL_TRUE,
				origin, origin, region, pitch, 0, pitch, 0, destination,
				0, null, null), "clEnqueueReadBufferRect");
		}
	}

	@Override
	public synchronized GpuPatternStatisticsResult computePatternStatisticsDouble(
		double[] aggregateInputs, int paddedSamples, int activeVariants, int variantCapacity,
		GpuPatternStatisticsPlan plan, boolean meanFill, int patternsPerBatch,
		int workGroupSize) {
		ensureOpen();
		if (kernel == null || precision != GpuPrecision.FP64)
			throw new GpuException("The OpenCL FP64 association kernel must be compiled first");
		GpuPatternStatisticsSupport.validate(aggregateInputs, paddedSamples, activeVariants,
			variantCapacity, plan, patternsPerBatch, workGroupSize);
		if (plan.rank() > 64)
			throw new GpuException("OpenCL compact pattern finalization supports at most 64 design columns");
		ensurePatternProgram();
		int rank = plan.rank();
		int tripledCapacity = Math.multiplyExact(variantCapacity, 3);
		int maximumRows = GpuPatternStatisticsSupport.roundUp(
			patternsPerBatch * plan.rowsPerPattern(), workGroupSize);
		double[] designMasks = new double[Math.multiplyExact(maximumRows, paddedSamples)];
		double[] upper = new double[Math.multiplyExact(patternsPerBatch, rank * rank)];
		double[] designSums = new double[Math.multiplyExact(patternsPerBatch, rank)];
		int[] observedCounts = new int[patternsPerBatch];
		double[] compact = new double[Math.multiplyExact(
			Math.multiplyExact(plan.patternCount(), activeVariants),
			GpuPatternStatisticsResult.VALUES_PER_CELL)];
		long aggregateBytes = Math.multiplyExact((long) aggregateInputs.length, Sizeof.cl_double);
		long maximumDesignBytes = Math.multiplyExact((long) designMasks.length, Sizeof.cl_double);
		long maximumProductBytes = Math.multiplyExact((long) maximumRows * tripledCapacity,
			Sizeof.cl_double);
		long maximumUpperBytes = Math.multiplyExact((long) upper.length, Sizeof.cl_double);
		long maximumSumsBytes = Math.multiplyExact((long) designSums.length, Sizeof.cl_double);
		long maximumObservedBytes = Math.multiplyExact((long) observedCounts.length, Sizeof.cl_int);
		long compactBytes = Math.multiplyExact((long) compact.length, Sizeof.cl_double);

		long setupStarted = profilingEnabled ? System.nanoTime() : 0;
		inputABuffer.ensureCapacity(maximumDesignBytes);
		inputBBuffer.ensureCapacity(aggregateBytes);
		outputBuffer.ensureCapacity(maximumProductBytes);
		patternUpperBuffer.ensureCapacity(maximumUpperBytes);
		patternSumsBuffer.ensureCapacity(maximumSumsBytes);
		patternObservedBuffer.ensureCapacity(maximumObservedBytes);
		patternCompactBuffer.ensureCapacity(compactBytes);
		long setupNanos = elapsed(setupStarted);

		long uploadNanos = 0;
		long computeNanos = 0;
		long uploadedBytes = aggregateBytes;
		long phaseStarted = profilingEnabled ? System.nanoTime() : 0;
		JoclGpuBackend.check(clEnqueueWriteBuffer(queue, inputBBuffer.handle(), CL_TRUE, 0,
			aggregateBytes, Pointer.to(aggregateInputs), 0, null, null),
			"clEnqueueWriteBuffer(pattern aggregate inputs)");
		uploadNanos += elapsed(phaseStarted);
		for (int first = 0; first < plan.patternCount(); first += patternsPerBatch) {
			int count = Math.min(patternsPerBatch, plan.patternCount() - first);
			int rowCapacity = GpuPatternStatisticsSupport.roundUp(
				count * plan.rowsPerPattern(), workGroupSize);
			plan.fillBatch(first, count, paddedSamples, rowCapacity, designMasks,
				upper, designSums, observedCounts);
			long designBytes = Math.multiplyExact((long) rowCapacity * paddedSamples,
				Sizeof.cl_double);
			long upperBytes = Math.multiplyExact((long) count * rank * rank, Sizeof.cl_double);
			long sumsBytes = Math.multiplyExact((long) count * rank, Sizeof.cl_double);
			long observedBytes = Math.multiplyExact((long) count, Sizeof.cl_int);
			phaseStarted = profilingEnabled ? System.nanoTime() : 0;
			JoclGpuBackend.check(clEnqueueWriteBuffer(queue, inputABuffer.handle(), CL_TRUE, 0,
				designBytes, Pointer.to(designMasks), 0, null, null),
				"clEnqueueWriteBuffer(pattern design)");
			JoclGpuBackend.check(clEnqueueWriteBuffer(queue, patternUpperBuffer.handle(), CL_TRUE, 0,
				upperBytes, Pointer.to(upper), 0, null, null),
				"clEnqueueWriteBuffer(pattern R)");
			JoclGpuBackend.check(clEnqueueWriteBuffer(queue, patternSumsBuffer.handle(), CL_TRUE, 0,
				sumsBytes, Pointer.to(designSums), 0, null, null),
				"clEnqueueWriteBuffer(pattern design sums)");
			JoclGpuBackend.check(clEnqueueWriteBuffer(queue, patternObservedBuffer.handle(), CL_TRUE, 0,
				observedBytes, Pointer.to(observedCounts), 0, null, null),
				"clEnqueueWriteBuffer(pattern counts)");
			uploadNanos += elapsed(phaseStarted);
			uploadedBytes += designBytes + upperBytes + sumsBytes + observedBytes;

			long localBytes = (long) (workGroupSize + 1) * (4L * workGroupSize)
				* Double.BYTES;
			phaseStarted = profilingEnabled ? System.nanoTime() : 0;
			JoclGpuBackend.check(clSetKernelArg(kernel, 0, Sizeof.cl_mem,
				Pointer.to(outputBuffer.handle())), "clSetKernelArg(pattern products)");
			JoclGpuBackend.check(clSetKernelArg(kernel, 1, Sizeof.cl_mem,
				Pointer.to(inputABuffer.handle())), "clSetKernelArg(pattern design)");
			JoclGpuBackend.check(clSetKernelArg(kernel, 2, Sizeof.cl_mem,
				Pointer.to(inputBBuffer.handle())), "clSetKernelArg(pattern aggregates)");
			JoclGpuBackend.check(clSetKernelArg(kernel, 3, localBytes, null),
				"clSetKernelArg(pattern local A)");
			JoclGpuBackend.check(clSetKernelArg(kernel, 4, localBytes, null),
				"clSetKernelArg(pattern local B)");
			JoclGpuBackend.check(clSetKernelArg(kernel, 5, Sizeof.cl_int,
				Pointer.to(new int[] {paddedSamples})), "clSetKernelArg(pattern samples)");
			JoclGpuBackend.check(clSetKernelArg(kernel, 6, Sizeof.cl_int,
				Pointer.to(new int[] {tripledCapacity})), "clSetKernelArg(pattern capacity)");
			JoclGpuBackend.check(clEnqueueNDRangeKernel(queue, kernel, 2, null,
				new long[] {GpuPatternStatisticsSupport.roundUp(activeVariants * 3,
					workGroupSize), rowCapacity},
				new long[] {workGroupSize, workGroupSize}, 0, null, null),
				"clEnqueueNDRangeKernel(pattern products)");
			setPatternFinalizeArguments(rank, tripledCapacity, activeVariants, first,
				meanFill);
			JoclGpuBackend.check(clEnqueueNDRangeKernel(queue, patternFinalizeKernel, 2,
				null, new long[] {GpuPatternStatisticsSupport.roundUp(activeVariants,
					workGroupSize), count}, new long[] {workGroupSize, 1}, 0, null, null),
				"clEnqueueNDRangeKernel(pattern finalization)");
			JoclGpuBackend.check(clFinish(queue), "clFinish(pattern statistics)");
			computeNanos += elapsed(phaseStarted);
		}

		phaseStarted = profilingEnabled ? System.nanoTime() : 0;
		JoclGpuBackend.check(clEnqueueReadBuffer(queue, patternCompactBuffer.handle(), CL_TRUE, 0,
			compactBytes, Pointer.to(compact), 0, null, null),
			"clEnqueueReadBuffer(compact pattern statistics)");
		long downloadNanos = elapsed(phaseStarted);
		lastExecutionMetrics = profilingEnabled
			? new GpuExecutionMetrics(setupNanos, uploadNanos, computeNanos, downloadNanos,
				uploadedBytes, compactBytes)
			: GpuExecutionMetrics.EMPTY;
		return new GpuPatternStatisticsResult(plan.patternCount(), activeVariants, compact);
	}

	@Override
	public synchronized double[] residualizeDoubleRows(double[] rowMajorValues, double[] rowMajorQ,
		int rowCount, int sampleCount, int covariateRank) {
		ensureOpen();
		validateResidualizationArguments(rowMajorValues == null ? 0 : rowMajorValues.length,
			rowMajorQ == null ? 0 : rowMajorQ.length, rowCount, sampleCount, covariateRank);
		ensureResidualProgram(GpuPrecision.FP64);
		long valuesBytes = Math.multiplyExact((long) rowMajorValues.length, Sizeof.cl_double);
		long qBytes = Math.multiplyExact((long) rowMajorQ.length, Sizeof.cl_double);
		long coefficientBytes = Math.multiplyExact((long) rowCount * covariateRank, Sizeof.cl_double);
		long phaseStart = profilingEnabled ? System.nanoTime() : 0;
		ensureResidualBuffers(valuesBytes, qBytes, coefficientBytes);
		double[] output = new double[rowMajorValues.length];
		long setupNanos = elapsed(phaseStart);

		boolean uploadProjection = !isCachedProjection(rowMajorQ, GpuPrecision.FP64,
			sampleCount, covariateRank);
		phaseStart = profilingEnabled ? System.nanoTime() : 0;
		JoclGpuBackend.check(clEnqueueWriteBuffer(queue, residualValuesBuffer.handle(), CL_TRUE, 0,
			valuesBytes, Pointer.to(rowMajorValues), 0, null, null), "clEnqueueWriteBuffer(residualValues)");
		if (uploadProjection) {
			JoclGpuBackend.check(clEnqueueWriteBuffer(queue, residualQBuffer.handle(), CL_TRUE, 0,
				qBytes, Pointer.to(rowMajorQ), 0, null, null), "clEnqueueWriteBuffer(residualQ)");
			rememberProjection(rowMajorQ, GpuPrecision.FP64, sampleCount, covariateRank);
		}
		long uploadNanos = elapsed(phaseStart);

		phaseStart = profilingEnabled ? System.nanoTime() : 0;
		executeResidualKernels(rowCount, sampleCount, covariateRank);
		long computeNanos = elapsed(phaseStart);

		phaseStart = profilingEnabled ? System.nanoTime() : 0;
		JoclGpuBackend.check(clEnqueueReadBuffer(queue, residualValuesBuffer.handle(), CL_TRUE, 0,
			valuesBytes, Pointer.to(output), 0, null, null), "clEnqueueReadBuffer(residualValues)");
		long downloadNanos = elapsed(phaseStart);
		lastExecutionMetrics = profilingEnabled
			? new GpuExecutionMetrics(setupNanos, uploadNanos, computeNanos, downloadNanos,
				valuesBytes + (uploadProjection ? qBytes : 0), valuesBytes)
			: GpuExecutionMetrics.EMPTY;
		return output;
	}

	@Override
	public synchronized float[] residualizeFloatRows(float[] rowMajorValues, float[] rowMajorQ,
		int rowCount, int sampleCount, int covariateRank) {
		ensureOpen();
		validateResidualizationArguments(rowMajorValues == null ? 0 : rowMajorValues.length,
			rowMajorQ == null ? 0 : rowMajorQ.length, rowCount, sampleCount, covariateRank);
		ensureResidualProgram(GpuPrecision.FP32);
		long valuesBytes = Math.multiplyExact((long) rowMajorValues.length, Sizeof.cl_float);
		long qBytes = Math.multiplyExact((long) rowMajorQ.length, Sizeof.cl_float);
		long coefficientBytes = Math.multiplyExact((long) rowCount * covariateRank, Sizeof.cl_float);
		long phaseStart = profilingEnabled ? System.nanoTime() : 0;
		ensureResidualBuffers(valuesBytes, qBytes, coefficientBytes);
		float[] output = new float[rowMajorValues.length];
		long setupNanos = elapsed(phaseStart);

		boolean uploadProjection = !isCachedProjection(rowMajorQ, GpuPrecision.FP32,
			sampleCount, covariateRank);
		phaseStart = profilingEnabled ? System.nanoTime() : 0;
		JoclGpuBackend.check(clEnqueueWriteBuffer(queue, residualValuesBuffer.handle(), CL_TRUE, 0,
			valuesBytes, Pointer.to(rowMajorValues), 0, null, null), "clEnqueueWriteBuffer(residualValues)");
		if (uploadProjection) {
			JoclGpuBackend.check(clEnqueueWriteBuffer(queue, residualQBuffer.handle(), CL_TRUE, 0,
				qBytes, Pointer.to(rowMajorQ), 0, null, null), "clEnqueueWriteBuffer(residualQ)");
			rememberProjection(rowMajorQ, GpuPrecision.FP32, sampleCount, covariateRank);
		}
		long uploadNanos = elapsed(phaseStart);

		phaseStart = profilingEnabled ? System.nanoTime() : 0;
		executeResidualKernels(rowCount, sampleCount, covariateRank);
		long computeNanos = elapsed(phaseStart);

		phaseStart = profilingEnabled ? System.nanoTime() : 0;
		JoclGpuBackend.check(clEnqueueReadBuffer(queue, residualValuesBuffer.handle(), CL_TRUE, 0,
			valuesBytes, Pointer.to(output), 0, null, null), "clEnqueueReadBuffer(residualValues)");
		long downloadNanos = elapsed(phaseStart);
		lastExecutionMetrics = profilingEnabled
			? new GpuExecutionMetrics(setupNanos, uploadNanos, computeNanos, downloadNanos,
				valuesBytes + (uploadProjection ? qBytes : 0), valuesBytes)
			: GpuExecutionMetrics.EMPTY;
		return output;
	}

	private long elapsed(long startedAtNanos) {
		return profilingEnabled ? System.nanoTime() - startedAtNanos : 0;
	}

	private final class DeviceBuffer extends NativeBuffer<cl_mem> {
		private final long flags;

		DeviceBuffer(long flags) {
			this.flags = flags;
		}

		@Override
		protected cl_mem allocate(long bytes) {
			int[] status = new int[1];
			cl_mem allocated = clCreateBuffer(context, flags, bytes, null, status);
			JoclGpuBackend.check(status[0], "clCreateBuffer");
			return allocated;
		}

		@Override
		protected void free(cl_mem buffer) {
			JoclGpuBackend.check(clReleaseMemObject(buffer), "clReleaseMemObject");
		}
	}

	private String getBuildLog(cl_program targetProgram) {
		long[] size = new long[1];
		JoclGpuBackend.check(clGetProgramBuildInfo(targetProgram, device.deviceId(), CL_PROGRAM_BUILD_LOG,
			0, null, size), "clGetProgramBuildInfo");
		byte[] log = new byte[(int) size[0]];
		JoclGpuBackend.check(clGetProgramBuildInfo(targetProgram, device.deviceId(), CL_PROGRAM_BUILD_LOG,
			log.length, Pointer.to(log), null), "clGetProgramBuildInfo");
		int length = log.length;
		while (length > 0 && log[length - 1] == 0) {
			length--;
		}
		return new String(log, 0, length, StandardCharsets.UTF_8);
	}

	private static void validateResidualizationArguments(int valuesLength, int qLength,
		int rowCount, int sampleCount, int covariateRank) {
		if (rowCount <= 0 || sampleCount <= 0 || covariateRank <= 0 || covariateRank > sampleCount)
			throw new IllegalArgumentException("Invalid residualization matrix dimensions");
		if (valuesLength != Math.multiplyExact(rowCount, sampleCount)
			|| qLength != Math.multiplyExact(sampleCount, covariateRank))
			throw new IllegalArgumentException("Residualization buffers do not match their matrix dimensions");
	}

	private void ensurePatternProgram() {
		if (patternProgram != null) return;
		String source = "#if defined(cl_khr_fp64)\n"
			+ "#pragma OPENCL EXTENSION cl_khr_fp64 : enable\n"
			+ "#elif defined(cl_amd_fp64)\n"
			+ "#pragma OPENCL EXTENSION cl_amd_fp64 : enable\n#endif\n"
			+ "__kernel void finalize_pattern_statistics("
			+ "__global const double* products, __global const double* upper, "
			+ "__global const double* design_sums, __global const int* observed, "
			+ "__global double* compact, const int rank, const int product_width, "
			+ "const int variants, const int first_pattern, const int mean_fill) {\n"
			+ "  int variant = get_global_id(0), pattern = get_global_id(1);\n"
			+ "  if (variant >= variants) return;\n"
			+ "  int rows_per_pattern = rank + 1;\n"
			+ "  int mask = (pattern * rows_per_pattern) * product_width + 3 * variant;\n"
			+ "  double called = products[mask];\n"
			+ "  double replacement = mean_fill ? (called > 0.0 ? products[mask + 1] / called : (0.0 / 0.0)) : 0.0;\n"
			+ "  double missing = (double)observed[pattern] - called;\n"
			+ "  double sum_squares = products[mask + 2] + missing * replacement * replacement;\n"
			+ "  double projection = 0.0;\n"
			+ "  double q[64];\n"
			+ "  for (int row = 0; row < rank; row++) {\n"
			+ "    int product = (pattern * rows_per_pattern + 1 + row) * product_width + 3 * variant;\n"
			+ "    double value = products[product + 1] + replacement * (design_sums[pattern * rank + row] - products[product]);\n"
			+ "    for (int previous = 0; previous < row; previous++) value -= upper[(pattern * rank + previous) * rank + row] * q[previous];\n"
			+ "    value /= upper[(pattern * rank + row) * rank + row];\n"
			+ "    q[row] = value; projection += value * value;\n"
			+ "  }\n"
			+ "  int target = ((first_pattern + pattern) * variants + variant) * 5;\n"
			+ "  compact[target] = replacement; compact[target + 1] = sum_squares - projection; compact[target + 2] = sum_squares; compact[target + 3] = called; compact[target + 4] = products[mask + 1];\n"
			+ "}\n";
		int[] status = new int[1];
		patternProgram = clCreateProgramWithSource(context, 1, new String[] {source}, null, status);
		JoclGpuBackend.check(status[0], "clCreateProgramWithSource(pattern statistics)");
		status[0] = clBuildProgram(patternProgram, 1,
			new org.jocl.cl_device_id[] {device.deviceId()}, null, null, null);
		if (status[0] != org.jocl.CL.CL_SUCCESS) {
			String buildLog = getBuildLog(patternProgram);
			int buildStatus = status[0];
			releasePatternResources();
			throw new GpuException("OpenCL pattern-statistics kernel build failed on "
				+ device.getName() + ": " + org.jocl.CL.stringFor_errorCode(buildStatus)
				+ " (" + buildStatus + ")\n" + buildLog);
		}
		patternFinalizeKernel = clCreateKernel(patternProgram,
			"finalize_pattern_statistics", status);
		JoclGpuBackend.check(status[0], "clCreateKernel(finalize_pattern_statistics)");
	}

	private void setPatternFinalizeArguments(int rank, int productWidth, int variants,
		int firstPattern, boolean meanFill) {
		JoclGpuBackend.check(clSetKernelArg(patternFinalizeKernel, 0, Sizeof.cl_mem,
			Pointer.to(outputBuffer.handle())), "clSetKernelArg(finalize products)");
		JoclGpuBackend.check(clSetKernelArg(patternFinalizeKernel, 1, Sizeof.cl_mem,
			Pointer.to(patternUpperBuffer.handle())), "clSetKernelArg(finalize R)");
		JoclGpuBackend.check(clSetKernelArg(patternFinalizeKernel, 2, Sizeof.cl_mem,
			Pointer.to(patternSumsBuffer.handle())), "clSetKernelArg(finalize sums)");
		JoclGpuBackend.check(clSetKernelArg(patternFinalizeKernel, 3, Sizeof.cl_mem,
			Pointer.to(patternObservedBuffer.handle())), "clSetKernelArg(finalize observed)");
		JoclGpuBackend.check(clSetKernelArg(patternFinalizeKernel, 4, Sizeof.cl_mem,
			Pointer.to(patternCompactBuffer.handle())), "clSetKernelArg(finalize output)");
		JoclGpuBackend.check(clSetKernelArg(patternFinalizeKernel, 5, Sizeof.cl_int,
			Pointer.to(new int[] {rank})), "clSetKernelArg(finalize rank)");
		JoclGpuBackend.check(clSetKernelArg(patternFinalizeKernel, 6, Sizeof.cl_int,
			Pointer.to(new int[] {productWidth})), "clSetKernelArg(finalize width)");
		JoclGpuBackend.check(clSetKernelArg(patternFinalizeKernel, 7, Sizeof.cl_int,
			Pointer.to(new int[] {variants})), "clSetKernelArg(finalize variants)");
		JoclGpuBackend.check(clSetKernelArg(patternFinalizeKernel, 8, Sizeof.cl_int,
			Pointer.to(new int[] {firstPattern})), "clSetKernelArg(finalize offset)");
		JoclGpuBackend.check(clSetKernelArg(patternFinalizeKernel, 9, Sizeof.cl_int,
			Pointer.to(new int[] {meanFill ? 1 : 0})), "clSetKernelArg(finalize fill)");
	}

	private void ensureResidualProgram(GpuPrecision requestedPrecision) {
		if (residualProgram != null && residualPrecision == requestedPrecision)
			return;
		releaseResidualProgram();
		String type = requestedPrecision == GpuPrecision.FP32 ? "float" : "double";
		String extension = requestedPrecision == GpuPrecision.FP64
			? "#if defined(cl_khr_fp64)\n#pragma OPENCL EXTENSION cl_khr_fp64 : enable\n"
				+ "#elif defined(cl_amd_fp64)\n#pragma OPENCL EXTENSION cl_amd_fp64 : enable\n#endif\n"
			: "";
		String source = extension + "#define DATATYPE " + type + "\n"
			+ "__kernel void projection_coefficients(__global const DATATYPE* values, "
			+ "__global const DATATYPE* q, __global DATATYPE* coefficients, "
			+ "const int samples, const int rank) {\n"
			+ "  int column = get_global_id(0), row = get_global_id(1);\n"
			+ "  if (column >= rank) return;\n"
			+ "  DATATYPE sum = (DATATYPE)0;\n"
			+ "  for (int sample = 0; sample < samples; sample++) "
			+ "sum += values[row * samples + sample] * q[sample * rank + column];\n"
			+ "  coefficients[row * rank + column] = sum;\n}\n"
			+ "__kernel void apply_projection(__global DATATYPE* values, "
			+ "__global const DATATYPE* q, __global const DATATYPE* coefficients, "
			+ "const int samples, const int rank) {\n"
			+ "  int sample = get_global_id(0), row = get_global_id(1);\n"
			+ "  if (sample >= samples) return;\n"
			+ "  DATATYPE fitted = (DATATYPE)0;\n"
			+ "  for (int column = 0; column < rank; column++) "
			+ "fitted += coefficients[row * rank + column] * q[sample * rank + column];\n"
			+ "  values[row * samples + sample] -= fitted;\n}\n";
		int[] status = new int[1];
		residualProgram = clCreateProgramWithSource(context, 1, new String[] { source }, null, status);
		JoclGpuBackend.check(status[0], "clCreateProgramWithSource(residualization)");
		status[0] = clBuildProgram(residualProgram, 1,
			new org.jocl.cl_device_id[] { device.deviceId() }, null, null, null);
		if (status[0] != org.jocl.CL.CL_SUCCESS) {
			String buildLog = getBuildLog(residualProgram);
			int buildStatus = status[0];
			releaseResidualProgram();
			throw new GpuException("OpenCL residualization kernel build failed on " + device.getName()
				+ ": " + org.jocl.CL.stringFor_errorCode(buildStatus) + " (" + buildStatus + ")\n" + buildLog);
		}
		residualCoefficientKernel = clCreateKernel(residualProgram, "projection_coefficients", status);
		JoclGpuBackend.check(status[0], "clCreateKernel(projection_coefficients)");
		residualApplyKernel = clCreateKernel(residualProgram, "apply_projection", status);
		JoclGpuBackend.check(status[0], "clCreateKernel(apply_projection)");
		residualPrecision = requestedPrecision;
		residualProjectionSource = null;
	}

	private void ensureResidualBuffers(long valuesBytes, long qBytes, long coefficientBytes) {
		residualValuesBuffer.ensureCapacity(valuesBytes);
		if (residualQBuffer.ensureCapacity(qBytes))
			residualProjectionSource = null;
		residualCoefficientsBuffer.ensureCapacity(coefficientBytes);
	}

	private void executeResidualKernels(int rowCount, int sampleCount, int covariateRank) {
		JoclGpuBackend.check(clSetKernelArg(residualCoefficientKernel, 0, Sizeof.cl_mem,
			Pointer.to(residualValuesBuffer.handle())), "clSetKernelArg(projection values)");
		JoclGpuBackend.check(clSetKernelArg(residualCoefficientKernel, 1, Sizeof.cl_mem,
			Pointer.to(residualQBuffer.handle())), "clSetKernelArg(projection Q)");
		JoclGpuBackend.check(clSetKernelArg(residualCoefficientKernel, 2, Sizeof.cl_mem,
			Pointer.to(residualCoefficientsBuffer.handle())), "clSetKernelArg(projection coefficients)");
		JoclGpuBackend.check(clSetKernelArg(residualCoefficientKernel, 3, Sizeof.cl_int,
			Pointer.to(new int[] { sampleCount })), "clSetKernelArg(projection samples)");
		JoclGpuBackend.check(clSetKernelArg(residualCoefficientKernel, 4, Sizeof.cl_int,
			Pointer.to(new int[] { covariateRank })), "clSetKernelArg(projection rank)");
		JoclGpuBackend.check(clEnqueueNDRangeKernel(queue, residualCoefficientKernel, 2, null,
			new long[] { covariateRank, rowCount }, null, 0, null, null),
			"clEnqueueNDRangeKernel(projection_coefficients)");

		JoclGpuBackend.check(clSetKernelArg(residualApplyKernel, 0, Sizeof.cl_mem,
			Pointer.to(residualValuesBuffer.handle())), "clSetKernelArg(apply values)");
		JoclGpuBackend.check(clSetKernelArg(residualApplyKernel, 1, Sizeof.cl_mem,
			Pointer.to(residualQBuffer.handle())), "clSetKernelArg(apply Q)");
		JoclGpuBackend.check(clSetKernelArg(residualApplyKernel, 2, Sizeof.cl_mem,
			Pointer.to(residualCoefficientsBuffer.handle())), "clSetKernelArg(apply coefficients)");
		JoclGpuBackend.check(clSetKernelArg(residualApplyKernel, 3, Sizeof.cl_int,
			Pointer.to(new int[] { sampleCount })), "clSetKernelArg(apply samples)");
		JoclGpuBackend.check(clSetKernelArg(residualApplyKernel, 4, Sizeof.cl_int,
			Pointer.to(new int[] { covariateRank })), "clSetKernelArg(apply rank)");
		JoclGpuBackend.check(clEnqueueNDRangeKernel(queue, residualApplyKernel, 2, null,
			new long[] { sampleCount, rowCount }, null, 0, null, null),
			"clEnqueueNDRangeKernel(apply_projection)");
		JoclGpuBackend.check(clFinish(queue), "clFinish(residualization)");
	}

	private boolean isCachedProjection(Object source, GpuPrecision projectionPrecision,
		int sampleCount, int covariateRank) {
		return residualProjectionSource == source && residualPrecision == projectionPrecision
			&& residualProjectionSamples == sampleCount && residualProjectionRank == covariateRank;
	}

	private void rememberProjection(Object source, GpuPrecision projectionPrecision,
		int sampleCount, int covariateRank) {
		residualProjectionSource = source;
		residualPrecision = projectionPrecision;
		residualProjectionSamples = sampleCount;
		residualProjectionRank = covariateRank;
	}

	@Override
	public synchronized void releaseResidualizationResources() {
		ensureOpen();
		GpuResource.closeAll(this::releaseResidualBuffers, this::releaseResidualProgram);
	}

	private void releaseResidualBuffers() {
		residualProjectionSource = null;
		residualProjectionSamples = residualProjectionRank = 0;
		GpuResource.closeAll(residualValuesBuffer, residualQBuffer, residualCoefficientsBuffer);
	}

	private void releaseResidualProgram() {
		if (residualCoefficientKernel != null) clReleaseKernel(residualCoefficientKernel);
		if (residualApplyKernel != null) clReleaseKernel(residualApplyKernel);
		if (residualProgram != null) clReleaseProgram(residualProgram);
		residualCoefficientKernel = residualApplyKernel = null;
		residualProgram = null;
		residualPrecision = null;
	}

	private void ensureOpen() {
		if (closed) {
			throw new GpuException("GPU context is closed");
		}
	}

	private void releaseProgramAndKernel() {
		if (kernel != null) {
			clReleaseKernel(kernel);
			kernel = null;
		}
		if (program != null) {
			clReleaseProgram(program);
			program = null;
		}
	}

	private void releasePatternResources() {
		if (patternFinalizeKernel != null) clReleaseKernel(patternFinalizeKernel);
		if (patternProgram != null) clReleaseProgram(patternProgram);
		patternFinalizeKernel = null;
		patternProgram = null;
		GpuResource.closeAll(patternUpperBuffer, patternSumsBuffer, patternObservedBuffer, patternCompactBuffer);
	}

	@Override
	public synchronized void close() {
		if (closed) {
			return;
		}
		closed = true;
		try {
			GpuResource.closeAll(this::releaseResidualBuffers, this::releaseResidualProgram,
				this::releasePatternResources, this::releaseProgramAndKernel,
				inputABuffer, inputBBuffer, outputBuffer,
				() -> { if (queue != null) JoclGpuBackend.check(clReleaseCommandQueue(queue), "clReleaseCommandQueue"); },
				() -> { if (context != null) JoclGpuBackend.check(clReleaseContext(context), "clReleaseContext"); });
		} finally {
			queue = null;
			context = null;
		}
	}
}
