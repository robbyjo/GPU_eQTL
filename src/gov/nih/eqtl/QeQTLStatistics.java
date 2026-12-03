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
 */
package gov.nih.eqtl;

import static java.lang.Math.log;
import static java.lang.Math.log10;
import static java.lang.Math.sqrt;

import net.sourceforge.jdistlib.T;
import gov.nih.gpu.GpuPrecision;

/** Production eQTL statistics derived from the standardized matrix product. */
public final class QeQTLStatistics {
    private static final double LOG10_OF_2 = log10(2);
    private static final double LOG_OF_10 = log(10);
    static final double FP64_CORRELATION_TOLERANCE = 1e-8;

    public record Result(double rSquared, double effect, double tStatistic, double log10P) { }

    private QeQTLStatistics() { }

    public static double validateCorrelation(double correlation, GpuPrecision precision) {
        if (!Double.isFinite(correlation))
            throw new IllegalArgumentException("GPU returned a non-finite correlation");
        // Genotype-outer correlations combine independently accumulated dot products
        // and residual variances (g'g minus the covariate projection). Near |r|=1,
        // cancellation can exceed 1e-10 even in FP64. Allow only a bounded 1e-8
        // overshoot, then clamp before R-squared and t/p inference. Values within
        // [-1, 1] are unchanged; larger errors and non-finite values remain fatal.
        double tolerance = precision == GpuPrecision.FP32 ? 1e-4 : FP64_CORRELATION_TOLERANCE;
        double absolute = Math.abs(correlation);
        if (absolute > 1 + tolerance)
            throw new IllegalArgumentException("GPU returned an invalid correlation " + correlation);
        return absolute > 1 ? Math.copySign(1.0, correlation) : correlation;
    }

    /** The four-decimal output format must preserve infinities and values outside long range. */
    static double roundForOutput(double value) {
        double scaled = value * 10000;
        if (!(Math.abs(scaled) < 0x1p63)) return value;
        return Math.round(scaled) / 10000.0;
    }

    /** Version 1 clipped infinite statistics when converting a simplified result to a long. */
    public static int outputFormatVersion(boolean simplify, boolean rSquaredOnly) {
        if (!simplify) return 0;
        return rSquaredOnly ? 1 : 2;
    }

    public static Result calculate(double correlation, double expressionStandardDeviation,
        double genotypeStandardDeviation, int errorDegreesOfFreedom, int degreesOfFreedomOffset) {
        double rSquared = correlation * correlation;
        double effect = correlation * expressionStandardDeviation / genotypeStandardDeviation;
        double absoluteT = sqrt(rSquared * errorDegreesOfFreedom / (1 - rSquared));
        double log10P = LOG10_OF_2 + T.cumulative(absoluteT,
            errorDegreesOfFreedom - degreesOfFreedomOffset, false, true) / LOG_OF_10;
        return new Result(rSquared, effect, Math.copySign(absoluteT, correlation), log10P);
    }
}
