/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import gov.nih.eqtl.io.QMatrixRowSource.Block;
import gov.nih.eqtl.io.QMissingnessScan;
import gov.nih.eqtl.settest.*;
import gov.nih.eqtl.settest.QVariantSetTable.Entry;
import gov.nih.eqtl.settest.QVariantSetTable.SetDefinition;
import gov.nih.gpu.SpectralLinearAlgebra;
import java.util.*;

/** A bounded group of overlapping sets for one exact trait mask and fitted covariance. */
final class QPooledSkatTile {
    private record Allele(String id, boolean alt) {}
    private record Variant(int index, double maf) {}
    private record Pattern(double[] values) {
        @Override public int hashCode() { return Arrays.hashCode(values); }
        @Override public boolean equals(Object o) { return o instanceof Pattern p && Arrays.equals(values,p.values); }
    }
    private final Map<Allele,Variant> variants = new HashMap<>();
    private final Set<String> present = new HashSet<>();
    private final double[] scores;
    private final double[][] covariance;

    QPooledSkatTile(List<SetDefinition> sets, Block block, QPooledPedigreeModel.Fit fit,
            QSetTestPolicy policy, double ceiling, boolean compress, QSetMatrixOperations ops) {
        Map<String,Integer> source = new HashMap<>();
        for (int i=0; i<block.rowCount(); i++) source.put(block.rowIds()[i],i);
        List<double[]> rows = new ArrayList<>();
        Map<Pattern,Integer> patterns = new HashMap<>();
        for (SetDefinition set : sets) for (Entry entry : set.entries()) {
            Integer index = source.get(entry.variantId());
            if (index == null) {
                if (policy.absentVariant() == QSetTestPolicy.FailurePolicy.ERROR)
                    throw new IllegalArgumentException("Absent set variant " + entry.variantId());
                continue;
            }
            String[] fields = entry.variantId().split(":",5);
            if (fields.length < 4) throw new IllegalArgumentException("Expected CHROM:POS:REF:ALT: " + entry.variantId());
            entry.requireExactAlleles(fields[2],fields[3]);
            present.add(entry.variantId());
            Allele allele = new Allele(entry.variantId(),entry.effectIsAlt());
            if (variants.containsKey(allele)) continue;
            double[] full = block.values()[index];
            double ac = 0; int calls = 0;
            for (double x : full) if (!QMissingnessScan.isMissing(x)) {
                if (!(x >= 0 && x <= 2)) throw new IllegalArgumentException("Invalid diploid dosage: " + entry.variantId());
                ac += x; calls++;
            }
            double mac = Math.min(ac,2.0*calls-ac), maf = mac/(2.0*calls);
            int row = -1;
            if (maf > 0 && maf < ceiling && policy.includes(maf,mac)) {
                double[] values = centered(full,fit.geometry.mask,entry.effectIsAlt(),policy.predictorMissing());
                if (values != null) {
                    Pattern key = new Pattern(values);
                    Integer previous = compress ? patterns.get(key) : null;
                    if (previous != null) row = previous;
                    else {
                        row = rows.size(); rows.add(values);
                        if (compress) patterns.put(key,row);
                    }
                }
            }
            variants.put(allele,new Variant(row,maf));
        }
        if (rows.isEmpty()) { scores = new double[0]; covariance = new double[0][]; return; }
        double[][] residuals = fit.skatResiduals(rows.toArray(double[][]::new),ops);
        double[][] u = ops.cross(residuals,new double[][]{fit.skatResponse()},"pooled-skat-scores");
        scores = new double[u.length];
        for (int i=0; i<u.length; i++) scores[i]=u[i][0];
        covariance = ops.cross(residuals,residuals,"pooled-skat-covariance");
    }

    private static double[] centered(double[] full,int[] mask,boolean alt,QMissingValuePolicy missing) {
        double[] values = new double[mask.length]; int called = 0; double sum = 0;
        for (int i=0; i<mask.length; i++) {
            double value = full[mask[i]];
            if (QMissingnessScan.isMissing(value)) {
                if (missing == QMissingValuePolicy.ERROR) throw new IllegalArgumentException("Missing pooled SKAT genotype");
                values[i] = Double.NaN;
            } else {
                values[i] = alt ? value : 2-value;
                sum += values[i]; called++;
            }
        }
        if (called == 0) return null;
        double fill = missing == QMissingValuePolicy.MEAN ? sum/called : 0;
        double mean = (sum + (mask.length-called)*fill)/mask.length;
        double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
        for (int i=0; i<values.length; i++) {
            values[i] = (Double.isNaN(values[i]) ? fill : values[i])-mean;
            min = Math.min(min,values[i]); max = Math.max(max,values[i]);
        }
        return max-min > 1e-12 ? values : null;
    }

    record Test(int requested,int absent,List<String> included,int patterns,QSetScoreDistribution.Result result) {}
    Test test(SetDefinition set,double cutoff,SpectralLinearAlgebra algebra) {
        Map<Integer,Double> weights = new LinkedHashMap<>();
        List<String> included = new ArrayList<>();
        int absent = 0;
        for (Entry entry : set.entries()) {
            if (!present.contains(entry.variantId())) { absent++; continue; }
            Variant v = variants.get(new Allele(entry.variantId(),entry.effectIsAlt()));
            if (v.index < 0 || v.maf >= cutoff) continue;
            included.add(entry.variantId());
            // A duplicate contributes w^2 g g' to the kernel. Combine its norm before forming U and C.
            weights.merge(v.index,entry.weight(),Math::hypot);
        }
        int[] index = weights.keySet().stream().mapToInt(Integer::intValue).toArray();
        double[] w = weights.values().stream().mapToDouble(Double::doubleValue).toArray();
        double[] u = new double[index.length]; double[][] c = new double[index.length][index.length];
        double trace = 0;
        for (int i=0; i<index.length; i++) {
            u[i] = w[i]*scores[index[i]];
            for (int j=0; j<index.length; j++) c[i][j] = w[i]*w[j]*covariance[index[i]][index[j]];
            trace += c[i][i];
        }
        if (!Double.isFinite(trace) || trace<0) throw new ArithmeticException("Invalid pooled SKAT trace");
        var result = trace==0 ? null : new QSetScoreDistribution(c,algebra,false).skat(u);
        return new Test(set.entries().size(),absent,included,index.length,result);
    }
}
