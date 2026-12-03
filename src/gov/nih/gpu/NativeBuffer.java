/* Copyright 2026 Roby Joehanes; GNU GPL version 3.0. */
package gov.nih.gpu;

/** A reusable allocation owned by one exclusive device context. */
public abstract class NativeBuffer<T> implements AutoCloseable {
	private T handle;
	private long capacity;

	protected abstract T allocate(long bytes);
	protected abstract void free(T buffer);

	public final T handle() {
		return handle;
	}

	/** Returns true when a new allocation was made and cached device contents are invalid. */
	public final boolean ensureCapacity(long bytes) {
		if (bytes <= 0) throw new IllegalArgumentException("Device buffer size must be positive");
		if (capacity >= bytes) return false;
		close();
		handle = allocate(bytes);
		capacity = bytes;
		return true;
	}

	@Override
	public final void close() {
		T previous = handle;
		handle = null;
		capacity = 0;
		if (previous != null) free(previous);
	}
}
