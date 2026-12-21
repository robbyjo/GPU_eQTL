/* Copyright 2026 Roby Joehanes; GNU GPL version 3.0. */
package gov.nih.gpu;

/**
 * Checked bounds of the rounded work rectangle in the row-major eQTL product.
 * B and C keep their original row pitch, even for a partial column tile.
 */
public record GpuMatrixTile(int rows, int columns, int shared, int stride, GpuPrecision precision) {
	public static GpuMatrixTile checked(int inputALength, int inputBLength, int outputElements,
			int widthA, int widthB, long[] global, long[] local, GpuPrecision precision) {
		if (global == null || local == null || global.length != 2 || local.length != 2)
			throw new IllegalArgumentException("The eQTL operation requires two-dimensional work sizes");
		if (global[0] <= 0 || global[1] <= 0 || global[0] > Integer.MAX_VALUE
				|| global[1] > Integer.MAX_VALUE || local[0] <= 0 || local[1] <= 0)
			throw new IllegalArgumentException("Invalid eQTL work dimensions");
		if (widthA <= 0 || widthB <= 0 || global[0] > widthB
				|| global[1] * widthA > inputALength || (long) widthA * widthB > inputBLength
				|| global[1] * widthB > outputElements)
			throw new IllegalArgumentException("Work dimensions exceed the supplied eQTL matrix buffers");
		return new GpuMatrixTile((int) global[1], (int) global[0], widthA, widthB, precision);
	}

	public boolean fullWidth() { return columns == stride; }
	public long pitchBytes() { return (long) stride * precision.bytes(); }
	public long rowBytes() { return (long) columns * precision.bytes(); }
	public long inputABytes() { return (long) rows * shared * precision.bytes(); }
	public long uploadedBytes() { return inputABytes() + rowBytes() * shared; }
	public long downloadedBytes() { return rowBytes() * rows; }
}
