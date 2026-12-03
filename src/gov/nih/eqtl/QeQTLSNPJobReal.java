/*
 * Roby Joehanes
 * 
 * Copyright 2011 Roby Joehanes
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
package gov.nih.eqtl;

import java.io.IOException;
import java.io.Writer;
import java.io.UncheckedIOException;
import java.util.Arrays;
import java.util.List;

import net.sourceforge.jdistlib.T;

import gov.nih.eqtl.datastructure.QGeneExpressionData;
import gov.nih.eqtl.datastructure.QGeneticSNPData;
import gov.nih.eqtl.datastructure.QSNPData;
import gov.nih.gpu.GpuContext;
import gov.nih.gpu.GpuContextPool;
import gov.nih.gpu.GpuPrecision;
import gov.nih.parallel.IGenericParallelJob;
import gov.nih.parallel.IJobOwner;
import gov.nih.parallel.QSynchronizedCounter;

import static java.lang.Math.log;
import static java.lang.Math.log10;
import static java.lang.Math.min;
import static java.lang.Math.signum;
import static java.lang.Math.sqrt;
import static gov.nih.gpu.GpuRuntime.DEFAULT_ALIGNMENT;
import static gov.nih.utils.QStringUtils.sLn;
import static gov.nih.utils.QStringUtils.csvField;

public class QeQTLSNPJobReal implements IGenericParallelJob, Runnable {
	static final double
		log10Of2 = log10(2),
		logOf10 = log(10);
	protected QGeneticSNPData popn;
	protected QGeneExpressionData expDataTbl;
	protected GpuContextPool contextPool;
	protected double expData[][], expSD[], snpSD[], flatETraits[], flatSNPs[], RSq0;
	protected float flatETraits32[], flatSNPs32[];
	protected int numETraitsPerBlock, numETraits, numSNPsPerBlock, numSNPs, numInds, nrow, blockSize, snpCol;
	protected int dfo, dfe, netdfe;
	protected boolean isAdditive;
	protected GpuPrecision precision;
	protected QSynchronizedCounter counter;
	protected QAnalysisProgress progress;
	protected Writer fw;

	/**
	 * Round up the number to the nearest multiple
	 * @param number
	 * @param multiple
	 * @return
	 */
	static final int roundUpNearestMultiple(int number, int multiple) {
		int rem = number % multiple;
		if (rem > 0)
			number = ((number / multiple) * multiple) + multiple;
		return number;
	}

	public QeQTLSNPJobReal(QGeneticSNPData popn, QGeneExpressionData expDataTbl, double[] expSD, double[] snpSD, GpuContextPool contextPool,
		int numETraitsPerBlock, int numSNPsPerBlock, int blockSize,
		int dfo, int dfe, double RSq0, boolean isAdditive, GpuPrecision precision,
		Writer fw, QSynchronizedCounter ct, QAnalysisProgress progress)
	{
		this.popn = popn;
		this.expDataTbl = expDataTbl;
		this.expData = expDataTbl.getData();
		this.contextPool = contextPool;
		this.numETraitsPerBlock = numETraitsPerBlock;
		this.numSNPsPerBlock = numSNPsPerBlock;
		this.isAdditive = isAdditive;
		this.precision = precision;
		this.expSD = expSD;
		this.snpSD = snpSD;
		this.dfe = dfe;
		this.dfo = dfo;
		netdfe = dfe - dfo;
		this.fw = fw;
		numSNPs = popn.getNumSNPs();
		numInds = popn.getNumIndividuals();
		numETraits = expData.length;
		snpCol = numSNPsPerBlock;
		nrow = roundUpNearestMultiple(numInds, DEFAULT_ALIGNMENT);
		this.blockSize = blockSize;
		if (precision == GpuPrecision.FP32) {
			flatETraits32 = new float[numETraitsPerBlock * nrow];
			flatSNPs32 = new float[snpCol * nrow];
		} else {
			flatETraits = new double[numETraitsPerBlock * nrow];
			flatSNPs = new double[snpCol * nrow];
		}
		this.RSq0 = RSq0;
		counter = ct;
		this.progress = progress;
	}

	@Override
	public void execute() {
		int iterNo = counter.next();
		if (iterNo >= 0)
		{
			do {
				execute(iterNo);
				iterNo = counter.next();
			} while (iterNo >= 0);
		}
	}

	public boolean execute(int eSNPBlockNo)
	{
		int
			curSNPOffset = eSNPBlockNo * numSNPsPerBlock,
			curNumSNPs = min(numSNPsPerBlock, numSNPs - curSNPOffset);
			//curSNPCol = 4 * curNumSNPs,
			//curSNPColAligned = roundUpNearestMultiple(curSNPCol, kDefaultAlignment);
		int nElems = Math.multiplyExact(numETraitsPerBlock, snpCol);
		if (curNumSNPs < numSNPsPerBlock) {
			if (precision == GpuPrecision.FP32)
				Arrays.fill(flatSNPs32, 0);
			else
				Arrays.fill(flatSNPs, 0);
		}

		//long time1, time2;
		//time1 = System.currentTimeMillis();
		List<QSNPData> snpList = popn.getSNPs();
		String[] geneID = expDataTbl.getGeneIDs();
		double[] xyResult = null;
		float[] xyResult32 = null;
		for (int k = 0; k < curNumSNPs; k++)
		{
			double[] snps = snpList.get(curSNPOffset+k).getSNPValues();
			for (int l = 0; l < numInds; l++) {
				int offset = l * snpCol + k;
				if (precision == GpuPrecision.FP32)
					flatSNPs32[offset] = (float) (snps[l] - 1);
				else
					flatSNPs[offset] = snps[l] - 1;
			}
		}
		//time2 = System.currentTimeMillis();
		//System.out.println("SNP filling time = " + (time2 - time1));

		for (int curETraitOffset = 0; curETraitOffset < numETraits; curETraitOffset += numETraitsPerBlock)
		{
			if (Thread.currentThread().isInterrupted())
				throw new java.util.concurrent.CancellationException("Association worker interrupted");
			if (QeQTLAnalysis.DEBUG)
				System.out.println(curSNPOffset+","+curETraitOffset);
			//time1 = System.currentTimeMillis();
			int
				curNumETraits = min(numETraitsPerBlock, numETraits - curETraitOffset);
				//curNumETraitsAligned = roundUpNearestMultiple(curNumETraits, kDefaultAlignment);
			if (curNumETraits < numETraitsPerBlock) {
				if (precision == GpuPrecision.FP32)
					Arrays.fill(flatETraits32, 0);
				else
					Arrays.fill(flatETraits, 0);
			}
			//System.out.println("curSNPCol = " + curSNPCol + ", curNumETraits = " + curNumETraits + ", numInds = " + numInds + ", nrow = " + nrow + ", blockSize = " + blockSize);
			for (int k = 0; k < curNumETraits; k++) {
				if (precision == GpuPrecision.FP32) {
					for (int sample = 0; sample < numInds; sample++)
						flatETraits32[nrow * k + sample] = (float) expData[curETraitOffset + k][sample];
				} else {
					System.arraycopy(expData[curETraitOffset+k], 0, flatETraits, nrow * k, numInds);
				}
			}
			//eTraitOffset[deviceNo] = i;
			//snpOffset[deviceNo] = j;
			GpuContext gpuContext = contextPool.reserveContext();
			try {
				long localMemoryBytes = (long) (blockSize + 1) * (4L * blockSize) * precision.bytes();
				int activeSnpColumns = roundUpNearestMultiple(curNumSNPs, blockSize);
				int activeETraits = roundUpNearestMultiple(curNumETraits, blockSize);
				if (precision == GpuPrecision.FP32)
					xyResult32 = gpuContext.executeFloatKernel(flatETraits32, flatSNPs32,
						nElems, localMemoryBytes, nrow, snpCol,
						new long[] { activeSnpColumns, activeETraits }, new long[] { blockSize, blockSize });
				else
					xyResult = gpuContext.executeDoubleKernel(flatETraits, flatSNPs,
						nElems, localMemoryBytes, nrow, snpCol,
						new long[] { activeSnpColumns, activeETraits }, new long[] { blockSize, blockSize });
			} finally {
				contextPool.releaseContext(gpuContext);
			}
			//time2 = System.currentTimeMillis();
			//System.out.println("GPU run time = " + (time2 - time1));

			//time1 = System.currentTimeMillis();
			for (int snpNo = 0; snpNo < curNumSNPs; snpNo++)
			{
				int curSNPNo = snpNo + curSNPOffset;
				String snpID = snpList.get(curSNPNo).getID();
				for (int eTraitNo = 0; eTraitNo < curNumETraits; eTraitNo++)
				{
					int
						curOffset = eTraitNo * snpCol + snpNo,
						curETraitNo = eTraitNo + curETraitOffset;
					String probesetID = geneID[curETraitNo];
					double
						rawEffect = QeQTLStatistics.validateCorrelation(
							precision == GpuPrecision.FP32 ? xyResult32[curOffset] : xyResult[curOffset], precision),
						RSq = rawEffect * rawEffect;
					if (RSq >= RSq0)
					{
						if (!QeQTLAnalysis.rsqOnly) {
							double
								realEffect = rawEffect * expSD[curETraitNo] / snpSD[curSNPNo],
								t = sqrt(RSq*dfe / (1 - RSq)),
								p = log10Of2 + T.cumulative(t, netdfe, false, true) / logOf10;
							if (QeQTLAnalysis.simplifyResult) {
								RSq = QeQTLStatistics.roundForOutput(RSq);
								realEffect = QeQTLStatistics.roundForOutput(realEffect);
								t = QeQTLStatistics.roundForOutput(t);
								p = QeQTLStatistics.roundForOutput(p);
							}
							writeResult(csvField(snpID) + "," + csvField(probesetID) + "," + RSq + "," + realEffect +
								"," + (signum(rawEffect) * t) + "," + p + sLn);
						} else {
							if (QeQTLAnalysis.simplifyResult) {
								RSq = QeQTLStatistics.roundForOutput(RSq);
							}
							writeResult(csvField(snpID) + "," + csvField(probesetID) + "," + RSq + (rawEffect < 0 ? ",-" : ",+") + sLn);
						}
					}
				}
			}
			xyResult = null;
			xyResult32 = null;
			progress.addComparisons((long) curNumSNPs * curNumETraits);
			//time2 = System.currentTimeMillis();
			//System.out.println("Post-processing time = " + (time2 - time1));
		}
		return true;
	}

	private void writeResult(String row) {
		try {
			synchronized (fw) {
				fw.write(row);
			}
		} catch (IOException e) {
			throw new UncheckedIOException("Cannot write association result", e);
		}
	}

	@Override
	public void setOwner(IJobOwner owner) {
	}

	@Override
	public IJobOwner getOwner() {
		return null;
	}

	@Override
	public void cancel() {
	}

	@Override
	public void run() {
		execute();
	}
}
