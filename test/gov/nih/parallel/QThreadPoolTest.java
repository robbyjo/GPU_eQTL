/* Copyright 2026 Roby Joehanes; GNU GPL version 3.0. */
package gov.nih.parallel;

import java.util.List;
import java.time.Duration;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.function.IntPredicate;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class QThreadPoolTest {
    @Test
    void terminationWakesIdleWorkersAndDrainsAcceptedJobs() throws Exception {
        QThreadPool pool = new QThreadPool(2);
        Thread[] workers = pool.mThreads.clone();
        for (Thread worker : workers) assertFalse(worker.isAlive());
        CountDownLatch active = new CountDownLatch(2);
        CountDownLatch release = new CountDownLatch(1);
        AtomicInteger completed = new AtomicInteger();
        Job blocked = () -> {
            active.countDown();
            try {
                if (!release.await(5, TimeUnit.SECONDS)) throw new AssertionError("Job never released");
            } catch (InterruptedException e) {
                throw new AssertionError("Shutdown interrupted an active job", e);
            }
        };
        try {
            pool.setAllowDuplicateJob(true);
            pool.addAllJobs(List.of(blocked, blocked));
            assertTrue(active.await(5, TimeUnit.SECONDS));
            pool.addJob((Job) completed::incrementAndGet);
            pool.terminate();
            pool.terminate();
            assertThrows(IllegalStateException.class, () -> pool.addJob(blocked));
        } finally {
            release.countDown();
            pool.terminate();
        }
        for (Thread worker : workers) {
            worker.join(5000);
            assertFalse(worker.isAlive());
        }
        assertEquals(1, completed.get());

        QThreadPool idle = new QThreadPool(1);
        Thread worker = idle.mThreads[0];
        CountDownLatch ran = new CountDownLatch(1);
        try {
            idle.addJob((Job) ran::countDown);
            assertTrue(ran.await(5, TimeUnit.SECONDS));
        } finally {
            idle.terminate();
        }
        worker.join(5000);
        assertFalse(worker.isAlive());
    }

    @Test
    void simpleJobFailureReachesCallerAndPoolStillExecutesJobs() {
        QThreadPool original = QThreadPool.mDefaultThreadPool;
        QThreadPool pool = new QThreadPool(1);
        QThreadPool.mDefaultThreadPool = pool;
        RuntimeException failure = new IllegalArgumentException("injected iteration failure");
        AtomicInteger completed = new AtomicInteger();
        try {
            SimpleJob failing = new SimpleJob(index -> { throw failure; });
            SimpleJob healthy = new SimpleJob(index -> { completed.incrementAndGet(); return true; });
            assertTimeoutPreemptively(Duration.ofSeconds(5), () -> {
                assertSame(failure, assertThrows(IllegalArgumentException.class,
                    () -> QParallelUtils.executeSimpleParallelJob(null, failing, 0, 1, 1)));
                assertNull(QParallelUtils.executeSimpleParallelJob(null, healthy, 0, 5, 2));
            });
            assertEquals(5, completed.get());
        } finally {
            pool.terminate();
            QThreadPool.mDefaultThreadPool = original;
        }
    }

    private interface Job extends IGenericParallelJob {
        default void setOwner(IJobOwner owner) {}
        default IJobOwner getOwner() { return null; }
        default void cancel() {}
    }

    private record SimpleJob(IntPredicate body) implements ISimpleParallelJob {
        public boolean execute(int index) { return body.test(index); }
        public ISimpleParallelJob clone() { return this; }
    }
}
