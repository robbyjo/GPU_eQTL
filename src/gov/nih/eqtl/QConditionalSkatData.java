/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import gov.nih.eqtl.io.QMissingnessScan;
import gov.nih.eqtl.io.QRawMatrixCache;
import gov.nih.eqtl.settest.*;
import gov.nih.eqtl.settest.QVariantSetTable.Entry;
import gov.nih.eqtl.QConditionalSkatWindows.Window;
import gov.nih.gpu.SpectralLinearAlgebra;
import java.io.IOException;
import java.util.*;

/** Mask/cutoff-specific, byte-bounded cache of aligned, centered rows; fitted projections are round-specific. */
final class QConditionalSkatData {
    private record Allele(String id, boolean alt) {}
    /** Lossless repeated-background representation for singleton/doubleton-heavy windows. */
    static final class Dosage {
        final int length;
        private final int hash;
        private final double[] dense, exceptions;
        private final int[] positions;
        private final double background;
        Dosage(double[] values) {
            length = values.length;
            hash = Arrays.hashCode(values);
            long candidate = 0;
            int votes = 0;
            for (double value : values) {
                long bits = Double.doubleToLongBits(value);
                if (votes == 0) candidate = bits;
                votes += candidate == bits ? 1 : -1;
            }
            int count = 0;
            for (double value : values) if (Double.doubleToLongBits(value) != candidate) count++;
            if (count*12L + 48 < length*8L && count*2L < length) {
                dense = null;
                positions = new int[count];
                exceptions = new double[count];
                background = Double.longBitsToDouble(candidate);
                for (int i = 0, k = 0; i < length; i++) if (Double.doubleToLongBits(values[i]) != candidate) {
                    positions[k] = i;
                    exceptions[k++] = values[i];
                }
            } else {
                dense = values;
                positions = null;
                exceptions = null;
                background = 0;
            }
        }
        double[] values() {
            if (dense != null) return dense;
            double[] result = new double[length];
            Arrays.fill(result, background);
            for (int i = 0; i < positions.length; i++) result[positions[i]] = exceptions[i];
            return result;
        }
        long bytes() { return dense == null ? 96 + 12L*positions.length : 64 + 8L*length; }
        @Override public int hashCode() { return hash; }
        @Override public boolean equals(Object o) {
            if (this == o) return true;
            if (!(o instanceof Dosage d) || hash != d.hash || length != d.length) return false;
            if (dense != null || d.dense != null) return Arrays.equals(dense, d.dense);
            return Double.doubleToLongBits(background) == Double.doubleToLongBits(d.background)
                && Arrays.equals(positions, d.positions) && Arrays.equals(exceptions, d.exceptions);
        }
    }
    /** Sparse carrier lists also retain their compact size when carriers occur near the end of the mask. */
    static final class Carriers {
        private final BitSet bits;
        private final int[] indices;
        Carriers(BitSet set) {
            int count = set.cardinality();
            if (4L*count < (set.length()+7L)/8) {
                bits = null;
                indices = new int[count];
                for (int i = set.nextSetBit(0), j = 0; i >= 0; i = set.nextSetBit(i + 1)) indices[j++] = i;
            } else {
                bits = BitSet.valueOf(set.toLongArray());
                indices = null;
            }
        }
        void addTo(BitSet set) {
            if (bits == null) for (int i : indices) set.set(i);
            else set.or(bits);
        }
        long bytes() { return bits == null ? 48 + 4L*indices.length : 72 + bits.size()/8L; }
    }
    record Row(Dosage dosage, Carriers carriers) {}
    record Member(Entry entry, Row row) {}
    record Flank(Window window, int absent, List<String> shared, List<Member> added) {
        List<String> ids() { return added.stream().map(m -> m.entry.variantId()).toList(); }
        int carriers() {
            BitSet union = new BitSet();
            for (Member m : added) m.row.carriers.addTo(union);
            return union.cardinality();
        }
        QConditionalSkatNull.Window condition() {
            return new QConditionalSkatNull.Window(window.set().id(), added.stream().map(m -> m.row.dosage.values()).toArray(double[][]::new),
                added.stream().mapToDouble(m -> m.entry.weight()).toArray());
        }
    }
    private static final Row EXCLUDED = new Row(null, null);
    private final QRawMatrixCache raw;
    private final int[] columns, mask;
    private final Map<String,Integer> indexes;
    private final QSetTestPolicy policy;
    private final boolean burden;
    private final double ceiling;
    private final long budget;
    private final LinkedHashMap<Allele,Row> cache = new LinkedHashMap<>(32, 0.75f, true);
    private long bytes;

    QConditionalSkatData(QRawMatrixCache raw, int[] columns, Map<String,Integer> indexes, int[] mask,
            QSetTestPolicy policy, double ceiling, long budget, String conditioning) {
        this.raw = raw;
        this.columns = columns;
        this.indexes = indexes;
        this.mask = mask;
        this.policy = policy;
        this.burden = "burden".equals(conditioning);
        this.ceiling = ceiling;
        this.budget = Math.min(budget, Runtime.getRuntime().maxMemory()/8);
    }

    // Raw blocks use every aligned participant, even for a sparse observed trait mask.
    static int rawBatchRows(int alignedSamples, long byteBudget) {
        long rowBytes = 32L + Double.BYTES * (long) alignedSamples;
        return (int) Math.min(Integer.MAX_VALUE, Math.max(1L, byteBudget / rowBytes));
    }

    List<Flank> prepare(List<Window> windows, Set<String> selected) throws IOException {
        Map<Allele, Row> tile = new HashMap<>();
        Map<Integer, List<Allele>> missing = new TreeMap<>();
        for (Window window : windows) for (Entry e : window.set().entries()) {
            Allele allele = new Allele(e.variantId(), e.effectIsAlt());
            if (tile.containsKey(allele)) continue;
            Integer index = indexes.get(e.variantId());
            if (index == null) {
                if (policy.absentVariant() == QSetTestPolicy.FailurePolicy.ERROR)
                    throw new IllegalArgumentException("Absent set variant " + e.variantId());
                continue;
            }
            Row hit = cache.get(allele);
            tile.put(allele, hit);
            if (hit == null) missing.computeIfAbsent(index, k -> new ArrayList<>(2)).add(allele);
        }
        if (!missing.isEmpty()) {
            int[] ids = missing.keySet().stream().mapToInt(Integer::intValue).toArray();
            int batch = rawBatchRows(columns.length, Math.min(32L << 20, Runtime.getRuntime().maxMemory() / 48));
            for (int start = 0; start < ids.length;) {
                int count = Math.min(batch, ids.length - start);
                var batchIds = count == ids.length ? ids : Arrays.copyOfRange(ids, start, start + count);
                var block = raw.readRows(batchIds, columns);
                for (int i = 0; i < count; i++) {
                    for (Allele allele : missing.get(batchIds[i])) {
                        if (!block.rowIds()[i].equals(allele.id)) throw new IOException("Raw row identity changed for " + allele.id);
                        Row row = row(block.values()[i], allele);
                        tile.put(allele, row);
                        remember(allele, row);
                    }
                }
                start += count;
            }
        }
        List<Flank> result = new ArrayList<>(windows.size());
        for (Window w : windows) {
            int absent = 0;
            List<String> shared = new ArrayList<>();
            List<Member> added = new ArrayList<>();
            for (Entry e : w.set().entries()) {
                Row r = tile.get(new Allele(e.variantId(), e.effectIsAlt()));
                if (r == null) absent++;
                else if (r != EXCLUDED) {
                    if (selected.contains(e.variantId())) shared.add(e.variantId());
                    else added.add(new Member(e, r));
                }
            }
            result.add(new Flank(w, absent, shared, added));
        }
        return result;
    }

    private Row row(double[] full, Allele allele) {
        double sum = 0;
        int calls = 0;
        for (double x : full) if (!QMissingnessScan.isMissing(x)) {
            if (!(x >= 0 && x <= 2)) throw new IllegalArgumentException("Invalid diploid dosage: " + allele.id);
            sum += x;
            calls++;
        }
        double mac = Math.min(sum, 2.0*calls-sum), maf = mac/(2.0*calls);
        if (!(maf > 0 && maf < ceiling && policy.includes(maf, mac))) return EXCLUDED;
        double[] dosage = burden && !allele.alt
            ? centeredBurdenRef(full, mask, policy.predictorMissing())
            : QPooledSkatTile.centered(full, mask, allele.alt, policy.predictorMissing());
        if (dosage == null) return EXCLUDED;
        boolean minorAlt = sum <= calls;
        BitSet carriers = new BitSet();
        for (int i = 0; i < mask.length; i++) {
            double value = full[mask[i]];
            if (!QMissingnessScan.isMissing(value) && (minorAlt ? value > 0 : value < 2)) carriers.set(i);
        }
        return new Row(new Dosage(dosage), new Carriers(carriers));
    }

    static double[] centeredBurdenRef(double[] full, int[] mask, QMissingValuePolicy missing) {
        // Zero replaces a missing dosage for either effect allele, so the two dosages
        // cease to be complements when a missing call participates in this mask.
        if (missing == QMissingValuePolicy.ZERO) {
            for (int index : mask) if (QMissingnessScan.isMissing(full[index]))
                return QPooledSkatTile.centered(full, mask, false, missing);
        }
        // Center before reversing the allele. Subtracting tiny fractional DS from two
        // first can create a spurious fixed effect when opposite terms should cancel.
        double[] dosage = QPooledSkatTile.centered(full, mask, true, missing);
        if (dosage != null) for (int i = 0; i < dosage.length; i++) dosage[i] = -dosage[i];
        return dosage;
    }

    private static long bytes(Row row) {
        return row == EXCLUDED ? 160 : 208 + row.dosage.bytes() + row.carriers.bytes();
    }
    private void remember(Allele allele, Row row) {
        long size = bytes(row);
        if (size > budget) return;
        var oldest = cache.entrySet().iterator();
        while (bytes > budget - size && oldest.hasNext()) {
            bytes -= bytes(oldest.next().getValue());
            oldest.remove();
        }
        cache.put(allele, row);
        bytes += size;
    }

    /** Reuse identical dosage patterns and their score/covariance products across a resident window tile. */
    static final class Products {
        private final IdentityHashMap<Row,Integer> rowIndex = new IdentityHashMap<>();
        private final double[][] scores, covariance;
        private final QConditionalSkatKernelSpace.Tile kernels;
        Products(List<Flank> flanks, QConditionalSkatNull fit, QSetMatrixOperations ops, boolean compress) {
            List<double[]> rows = new ArrayList<>();
            Map<Dosage,Integer> patterns = new HashMap<>();
            for (Flank f : flanks) for (Member m : f.added) {
                if (rowIndex.containsKey(m.row)) continue;
                int index = rows.size();
                if (compress) {
                    Integer prior = patterns.putIfAbsent(m.row.dosage, index);
                    if (prior != null) index = prior;
                }
                if (index == rows.size()) rows.add(m.row.dosage.values());
                rowIndex.put(m.row, index);
            }
            if (rows.isEmpty()) {
                scores = covariance = new double[0][];
                kernels = null;
                return;
            }
            double[][] centered = rows.toArray(double[][]::new);
            kernels = fit.kernelContrasts(centered);
            double[][] residuals = fit.residuals(centered, ops);
            scores = ops.cross(residuals, new double[][]{fit.response()}, "conditional-skat-score");
            covariance = ops.cross(residuals, residuals, "conditional-skat-covariance");
        }
        record Test(int rank, double statistic, double p, String method) {}
        record Assessment(Test result, boolean redundantKernel) {}
        Assessment test(Flank f, SpectralLinearAlgebra algebra, double responseScale) {
            Map<Integer, Double> weights = new LinkedHashMap<>();
            for (Member m : f.added) weights.merge(rowIndex.get(m.row), m.entry.weight(), Math::hypot);
            int[] ids = weights.keySet().stream().mapToInt(Integer::intValue).toArray();
            double[] w = weights.values().stream().mapToDouble(Double::doubleValue).toArray();
            double[] u = new double[ids.length];
            double[][] c = new double[ids.length][ids.length];
            double trace = 0;
            for (int i = 0; i < ids.length; i++) {
                u[i] = w[i]*scores[ids[i]][0];
                for (int j = 0; j < ids.length; j++) c[i][j] = w[i]*w[j]*covariance[ids[i]][ids[j]];
                trace += c[i][i];
            }
            if (trace == 0) return new Assessment(null, false);
            if (!(Double.isFinite(trace) && trace > 0)) throw new ArithmeticException("Invalid conditional SKAT trace");
            if (kernels != null && !kernels.distinguishable(ids, w)) return new Assessment(null, true);
            QSetScoreDistribution law = new QSetScoreDistribution(c, algebra, false);
            var r = law.skat(u);
            return new Assessment(new Test(law.rank(), r.statistic()/responseScale/responseScale, r.p(), r.method()), false);
        }
    }
}
