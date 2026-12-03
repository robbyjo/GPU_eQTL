/*
 * Roby Joehanes
 * 
 * Copyright 2007 Roby Joehanes.
 * This file is distributed under the GNU General Public License version 3.0.
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, version 3 of the License.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */
package gov.nih.parallel;

import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.atomic.AtomicReference;

/**
 * 
 * @author Roby Joehanes
 *
 */
public class QParallelUtils
{
	public static final void waitOnLock(ILockable lock)
	{
		boolean interrupted = false;
		try {
			synchronized (lock) {
				while (lock.hasNext()) {
					try {
						lock.wait();
					} catch (InterruptedException e) {
						interrupted = true;
					}
				}
			}
		} finally {
			if (interrupted) Thread.currentThread().interrupt();
		}
	}

	/**
	 * Set up a simple parallel job that repeats from <tt>startIter</tt> to <tt>endIter</tt> and run in <tt>numThreads</tt>
	 * threads.
	 * @param owner
	 * @param job
	 * @param startIter
	 * @param endIter
	 * @param numThreads
	 * @return resumable state
	 */
	public static final QParallelJobState executeSimpleParallelJob(IJobOwner owner, ISimpleParallelJob job, int startIter, int endIter, int numThreads)
	{
		return runJobs(owner, job, new QSynchronizedCounter(startIter, endIter), numThreads);
	}

	public static final QParallelJobState resumeParallelJob(QParallelJobState state)
	{
		if (state == null || !state.isResumable())
			return null;
		return runJobs(state.getOwner(), state.getJob(), state.getCounter(), state.getNumThreads());
	}

	private static QParallelJobState runJobs(IJobOwner owner, ISimpleParallelJob job,
		QSynchronizedCounter counter, int numThreads)
	{
		if (numThreads <= 0) throw new IllegalArgumentException("Worker count must be positive");
		List<QSimpleParallelJob> jobs = new ArrayList<>(numThreads);
		AtomicReference<Throwable> failure = new AtomicReference<>();
		QSynchronizedCounter lock = new QSynchronizedCounter(0, numThreads);
		for (int i = 0; i < numThreads; i++)
			jobs.add(new QSimpleParallelJob(i, owner, job.clone(), counter, lock, failure));
		QThreadPool.mDefaultThreadPool.addAllJobs(jobs);
		waitOnLock(lock);
		Throwable problem = failure.get();
		if (problem instanceof RuntimeException exception) throw exception;
		if (problem instanceof Error error) throw error;
		return counter.hasNext() ? new QParallelJobState(owner, job, counter, numThreads) : null;
	}

	/**
	 * Same as <tt>executeSimpleParallelJob(owner, job, numIterations, QThreadPool.kDefaultNumThreads);</tt>
	 * @param owner
	 * @param job
	 * @param numIterations
	 */
	public static final QParallelJobState executeSimpleParallelJob(IJobOwner owner, ISimpleParallelJob job, int numIterations)
	{	return executeSimpleParallelJob(owner, job, 0, numIterations, QThreadPool.kDefaultNumThreads); }

	public static final QParallelJobState executeSimpleParallelJob(IJobOwner owner, ISimpleParallelJob job, int startIter, int endIter)
	{	return executeSimpleParallelJob(owner, job, startIter, endIter, QThreadPool.kDefaultNumThreads); }

	/**
	 * Same as <tt>executeSimpleParallelJob(null, job, numIterations, QThreadPool.kDefaultNumThreads);</tt>
	 * @param job
	 * @param numIterations
	 */
	public static final QParallelJobState executeSimpleParallelJob(ISimpleParallelJob job, int numIterations)
	{	return executeSimpleParallelJob(null, job, 0, numIterations, QThreadPool.kDefaultNumThreads); }

	public static final QParallelJobState executeSimpleParallelJob(ISimpleParallelJob job, int startIter, int endIter)
	{	return executeSimpleParallelJob(null, job, startIter, endIter, QThreadPool.kDefaultNumThreads); }

	/**
	 * Execute the job serially. For debugging
	 * @param job
	 * @param numIterations
	 */
	public static final void executeJobSerially(ISimpleParallelJob job, int numIterations)
	{	executeJobSerially(job, 0, numIterations); }

	public static final void executeJobSerially(ISimpleParallelJob job, int startIter, int endIter)
	{
		for (int iterNo = startIter; iterNo < endIter; iterNo++)
			job.execute(iterNo);
	}
}
