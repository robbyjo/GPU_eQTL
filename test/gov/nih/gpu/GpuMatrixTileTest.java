/* Copyright 2026 Roby Joehanes; GNU GPL version 3.0. */
package gov.nih.gpu;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;

import org.junit.jupiter.api.Test;

class GpuMatrixTileTest {
	@Test
	void partialColumnsKeepPitchAndTrafficUsesLongByteCounts() {
		long[] global = { 16, 32 };
		long[] local = { 16, 16 };
		GpuMatrixTile tile = GpuMatrixTile.checked(32 * 64, 64 * 48, 32 * 48,
			64, 48, global, local, GpuPrecision.FP64);
		assertEquals(48 * 8, tile.pitchBytes());
		assertEquals(16 * 8, tile.rowBytes());
		assertEquals((32 + 16) * 64 * 8, tile.uploadedBytes());
		assertEquals(32 * 16 * 8, tile.downloadedBytes());
		GpuMatrixTile large = GpuMatrixTile.checked(1 << 30, 1 << 29, 32 * 16,
			1 << 25, 16, global, local, GpuPrecision.FP32);
		assertEquals(6L << 30, large.uploadedBytes());
	}

	@Test
	void rejectsIncompleteRowsAndOversizedWorkBeforeSubmission() {
		long[] global = { 16, 32 };
		long[] local = { 16, 16 };
		for (int[] lengths : new int[][] { { 2047, 3072, 1536 }, { 2048, 3071, 1536 },
				{ 2048, 3072, 1535 } }) {
			assertThrows(IllegalArgumentException.class, () -> GpuMatrixTile.checked(
				lengths[0], lengths[1], lengths[2], 64, 48, global, local, GpuPrecision.FP64));
		}
		for (long[] work : new long[][] { { 49, 32 }, { 16, 0 }, { 16, 1L << 32 }, { 16 } }) {
			assertThrows(IllegalArgumentException.class, () -> GpuMatrixTile.checked(
				2048, 3072, 1536, 64, 48, work, local, GpuPrecision.FP64));
		}
	}
}
