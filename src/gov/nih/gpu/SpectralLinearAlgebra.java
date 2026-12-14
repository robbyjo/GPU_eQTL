/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.gpu;

/** CPU geometry for explicitly selected Gaussian spectral null fits. Row-major FP64. */
public interface SpectralLinearAlgebra extends AutoCloseable {
    record ThinSvd(double[] values, double[] left) { }
    /** Direct thin SVD, left vectors in row-major order, singular values descending. */
    ThinSvd thinSvd(double[] matrix, int rows, int columns);
    record Eigen(double[] values, double[] vectors) { }
    record QrProjection(double[] residual, double[] orthonormalColumns, double[] upper) { }
    static SpectralLinearAlgebra open() {
        return new gov.nih.gpu.cpu.CpuSpectralLinearAlgebra();
    }
    String identity();
    double[] complement(double[][] orthonormalColumns);
    Eigen eigen(double[] symmetric, int dimension);
    /** Values-only mode avoids forming eigenvectors for ordinary SKAT. */
    default Eigen eigen(double[] symmetric, int dimension, boolean vectors) {
        Eigen result = eigen(symmetric,dimension);
        return vectors ? result : new Eigen(result.values(),null);
    }
    /** Thin full-rank QR and (I-QQ')response; returns row-major Q and R without
     * forming A'A or a full Q. Input arrays are not modified. */
    QrProjection projectResidual(double[] matrix, double[] response, int rows, int columns);
    double[] multiply(double[] left, boolean transposeLeft, double[] right,
        boolean transposeRight, int rows, int columns, int shared);
    double[] solvePositive(double[] matrix, int dimension, double[] right, int columns);
    @Override void close();
}
