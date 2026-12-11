/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import gov.nih.gpu.GpuContext;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.concurrent.Callable;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;
import java.util.function.IntConsumer;

/** Bounded, run-owned workers for independent rows of a conditional CPU tile. */
final class QConditionalRowWorkers implements AutoCloseable {
    static final QConditionalRowWorkers SERIAL = new QConditionalRowWorkers(1);
    private static final int MIN_ROWS_PER_TASK = 8;
    private final int threads;
    private final ExecutorService executor;

    private QConditionalRowWorkers(int threads) {
        this.threads = threads;
        executor = threads == 1 ? null : Executors.newFixedThreadPool(threads);
    }

    static QConditionalRowWorkers open(int requested, GpuContext[] contexts) {
        int threads = Math.min(requested, Runtime.getRuntime().availableProcessors());
        if (threads < 2 || (contexts != null && Arrays.stream(contexts)
                .anyMatch(context -> !"cpu".equalsIgnoreCase(context.getDevice().getBackendName()))))
            return SERIAL;
        return new QConditionalRowWorkers(threads);
    }

    int workersFor(int rows) {
        return rows == 0 ? 0 : Math.min(threads, Math.max(1, rows / MIN_ROWS_PER_TASK));
    }

    void forEach(int rows, IntConsumer action) {
        int tasks = workersFor(rows);
        if (tasks < 2) {
            for (int i = 0; i < rows; i++) action.accept(i);
            return;
        }
        List<Callable<Void>> chunks = new ArrayList<>(tasks);
        for (int task = 0; task < tasks; task++) {
            int from = (int) ((long) task * rows / tasks);
            int to = (int) ((long) (task + 1) * rows / tasks);
            chunks.add(() -> {
                for (int i = from; i < to; i++) {
                    if (Thread.currentThread().isInterrupted()) throw new InterruptedException();
                    action.accept(i);
                }
                return null;
            });
        }
        try {
            for (Future<Void> chunk : executor.invokeAll(chunks)) chunk.get();
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            throw new IllegalStateException("Conditional CPU tile was interrupted", e);
        } catch (ExecutionException e) {
            Throwable cause = e.getCause();
            if (cause instanceof RuntimeException r) throw r;
            if (cause instanceof Error error) throw error;
            throw new IllegalStateException("Conditional CPU tile failed", cause);
        }
    }

    @Override public void close() {
        if (executor == null) return;
        executor.shutdownNow();
        boolean interrupted = false;
        while (!executor.isTerminated()) {
            try {
                executor.awaitTermination(1, TimeUnit.SECONDS);
            } catch (InterruptedException e) {
                interrupted = true;
            }
        }
        if (interrupted) Thread.currentThread().interrupt();
    }
}
