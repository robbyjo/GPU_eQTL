/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.*;

import java.util.concurrent.CountDownLatch;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicReference;
import org.junit.jupiter.api.Assumptions;
import org.junit.jupiter.api.Test;

class QConditionalRowWorkersTest {
    @Test void interruptedSerialAndSmallTilesStopBeforeTheNextRow() {
        for (int requested : new int[]{1, 2}) {
            try (var workers = QConditionalRowWorkers.open(requested, null)) {
                var rows = new AtomicInteger();
                try {
                    var error = assertThrows(IllegalStateException.class, () -> workers.forEach(4, row -> {
                        rows.incrementAndGet();
                        Thread.currentThread().interrupt();
                    }));
                    assertInstanceOf(InterruptedException.class, error.getCause());
                    assertTrue(Thread.currentThread().isInterrupted());
                    assertEquals(1, rows.get());
                } finally {
                    Thread.interrupted();
                }
            }
        }
    }

    @Test void interruptedParallelTileWaitsForItsActiveRowToExit() throws Exception {
        Assumptions.assumeTrue(Runtime.getRuntime().availableProcessors() >= 2);
        var entered = new CountDownLatch(1);
        var cancelled = new CountDownLatch(1);
        var finish = new CountDownLatch(1);
        var returned = new CountDownLatch(1);
        var left = new AtomicBoolean();
        var failure = new AtomicReference<Throwable>();
        var interruptPreserved = new AtomicBoolean();

        try (var workers = QConditionalRowWorkers.open(2, null)) {
            Thread producer = new Thread(() -> {
                try {
                    workers.forEach(16, row -> {
                        if (row != 0) return;
                        entered.countDown();
                        boolean done = false;
                        while (!done) {
                            try {
                                finish.await();
                                done = true;
                            } catch (InterruptedException e) {
                                // A CPU operation already in progress can finish after cancellation is requested.
                                cancelled.countDown();
                            }
                        }
                        left.set(true);
                    });
                } catch (Throwable error) {
                    failure.set(error);
                    interruptPreserved.set(Thread.currentThread().isInterrupted());
                } finally {
                    returned.countDown();
                }
            });
            producer.start();
            try {
                assertTrue(entered.await(10, TimeUnit.SECONDS));
                producer.interrupt();
                assertTrue(cancelled.await(10, TimeUnit.SECONDS));
                assertFalse(returned.await(300, TimeUnit.MILLISECONDS), "A tile returned while its row still owned its output");
            } finally {
                finish.countDown();
                producer.join(10000);
            }
            assertFalse(producer.isAlive());
            assertTrue(left.get());
            assertInstanceOf(IllegalStateException.class, failure.get());
            assertInstanceOf(InterruptedException.class, failure.get().getCause());
            assertTrue(interruptPreserved.get());
        }
    }
}
