/* Copyright 2026 Roby Joehanes; GNU GPL version 3.0. */
package gov.nih.gpu;

import org.junit.jupiter.api.Test;
import java.util.ArrayList;
import java.util.List;
import static org.junit.jupiter.api.Assertions.*;

class NativeBufferTest {
	@Test
	void teardownReleasesOtherResourcesAfterDriverFailures() {
		List<String> released = new ArrayList<>();
		RuntimeException first = new GpuException("buffer failed");
		LinkageError second = new UnsatisfiedLinkError("module failed");
		GpuException error = assertThrows(GpuException.class, () -> GpuResource.closeAll(
			() -> { throw first; }, () -> released.add("second buffer"),
			() -> { throw second; }, () -> released.add("context")));
		assertEquals(List.of("second buffer", "context"), released);
		assertSame(first, error.getCause());
		assertArrayEquals(new Throwable[] {second}, error.getSuppressed());
	}

	@Test
	void failedGrowthLeavesNoFreedHandleAndCanRetrySmaller() {
		List<Long> freed = new ArrayList<>();
		NativeBuffer<Long> buffer = new NativeBuffer<>() {
			protected Long allocate(long bytes) {
				if (bytes > 1024) throw new GpuException("injected allocation failure");
				return bytes;
			}
			protected void free(Long handle) { freed.add(handle); }
		};
		assertTrue(buffer.ensureCapacity(512));
		assertFalse(buffer.ensureCapacity(256));
		assertThrows(GpuException.class, () -> buffer.ensureCapacity(2048));
		assertNull(buffer.handle());
		buffer.close();
		assertEquals(List.of(512L), freed);
		assertTrue(buffer.ensureCapacity(256));
		assertEquals(256L, buffer.handle().longValue());
		buffer.close();
		buffer.close();
		assertEquals(List.of(512L, 256L), freed);
	}
}
