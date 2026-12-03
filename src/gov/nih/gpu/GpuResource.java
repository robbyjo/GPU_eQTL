/* Copyright 2026 Roby Joehanes; GNU GPL version 3.0. */
package gov.nih.gpu;

/** A compute resource that can be released without a checked exception. */
@FunctionalInterface
public interface GpuResource extends AutoCloseable {
	@Override void close();

	/** Attempt every release in order, preserving any driver failures. */
	static void closeAll(GpuResource... resources) {
		GpuException failure = null;
		for (GpuResource resource : resources) {
			try {
				resource.close();
			} catch (RuntimeException | LinkageError e) {
				if (failure == null) failure = new GpuException("Failed to release GPU resources", e);
				else failure.addSuppressed(e);
			}
		}
		if (failure != null) throw failure;
	}
}
