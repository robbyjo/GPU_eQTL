/*
 * Copyright 2026 Roby Joehanes
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, version 3 of the License.
 */
package gov.nih.gpu;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.Collections;
import java.util.Deque;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Set;

/** Thread-safe pool that gives each worker exclusive access to a GPU context. */
public final class GpuContextPool implements AutoCloseable {
	private final List<GpuContext> allContexts;
	private final Deque<GpuContext> availableContexts;
	private final Set<GpuContext> reserved = Collections.newSetFromMap(new IdentityHashMap<>());
	private final boolean closeContexts;
	private boolean closed;

	public GpuContextPool(GpuContext[] contexts) {
		this(contexts == null ? Collections.<GpuContext>emptyList() : Arrays.asList(contexts), true);
	}

	public GpuContextPool(Collection<? extends GpuContext> contexts) {
		this(contexts, true);
	}

	private GpuContextPool(Collection<? extends GpuContext> contexts, boolean closeContexts) {
		if (contexts == null) {
			throw new IllegalArgumentException("contexts must not be null");
		}
		allContexts = new ArrayList<GpuContext>(contexts);
		Set<GpuContext> unique = Collections.newSetFromMap(new IdentityHashMap<>());
		for (GpuContext context : allContexts)
			if (context == null || !unique.add(context))
				throw new IllegalArgumentException("GPU contexts must be distinct and non-null");
		availableContexts = new ArrayDeque<GpuContext>(allContexts);
		this.closeContexts = closeContexts;
	}

	/** A temporary exclusive pool whose close operation leaves the contexts open. */
	public static GpuContextPool borrowed(GpuContext[] contexts) {
		return new GpuContextPool(
			contexts == null ? Collections.<GpuContext>emptyList() : Arrays.asList(contexts), false);
	}

	public synchronized List<GpuContext> getAllContexts() {
		return Collections.unmodifiableList(new ArrayList<GpuContext>(allContexts));
	}

	public synchronized int getNumContexts() {
		return allContexts.size();
	}

	public synchronized GpuContext reserveContext() {
		if (allContexts.isEmpty())
			throw new GpuException("No GPU contexts in pool");
		while (availableContexts.isEmpty() && !closed) {
			try {
				wait();
			} catch (InterruptedException e) {
				Thread.currentThread().interrupt();
				throw new GpuException("Interrupted while waiting for a GPU context", e);
			}
		}
		if (closed) {
			throw new GpuException("GPU context pool is closed");
		}
		GpuContext context = availableContexts.removeFirst();
		reserved.add(context);
		return context;
	}

	public synchronized void releaseContext(GpuContext context) {
		if (!closed && reserved.remove(context)) {
			availableContexts.addLast(context);
			notifyAll();
		}
	}

	@Override
	public synchronized void close() {
		if (closed) {
			return;
		}
		closed = true;
		availableContexts.clear();
		reserved.clear();
		notifyAll();
		if (closeContexts)
			closeAll(allContexts);
	}

	static void closeAll(Collection<GpuContext> contexts) {
		GpuException failure = null;
		for (GpuContext context : contexts) {
			try {
				context.close();
			} catch (RuntimeException | LinkageError e) {
				if (failure == null) failure = new GpuException("Failed to close GPU contexts", e);
				else failure.addSuppressed(e);
			}
		}
		if (failure != null) throw failure;
	}
}
