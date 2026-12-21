/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import gov.nih.eqtl.io.QRawMatrixCache;
import gov.nih.eqtl.QConditionalSkatData.Flank;
import gov.nih.eqtl.QConditionalSkatData.Products;
import gov.nih.eqtl.QConditionalSkatData.Products.Test;
import gov.nih.eqtl.QConditionalSkatWindows.Window;
import gov.nih.eqtl.QPooledScoreRunner.CisIndex;
import gov.nih.eqtl.settest.*;
import gov.nih.gpu.SpectralLinearAlgebra;
import java.io.IOException;
import java.io.Writer;
import java.util.*;

/** Forward conditional SKAT, with one refitted null per selected state and independent selection per MAF ceiling. */
final class QConditionalSkatSelection {
    static final String HEADER = "Set_ID,Trait_ID,Stage,Step,MAF_upper_exclusive,N,Conditioning,Prior_windows,Shared_variants,Added_variants,Added_carriers,Conditional_rank,Added_fixed_rank,Statistic,P_value,log10P,P_value_method,Added_variant_IDs,Sample_mask,Fixed_rank,Null_residual_DF";
    static final String AUDIT = "Trait_ID\tMAF_upper_exclusive\tStage\tStep\tSet_ID\tN\tConditioning\tPrior_windows\tRequested\tAbsent\tShared\tAdded\tAdded_carriers\tConditional_rank\tAdded_fixed_rank\tStatus\tStatistic\tP_value\tP_value_method\tShared_variant_IDs\tAdded_variant_IDs\tVariance_components\tREML_logLik\tMax_projected_score\tSample_mask\tFixed_rank\tNull_residual_DF";

    private final QeQTLAnalysisConfig config;
    private final QConditionalSkatWindows windows;
    private final QSetTestPolicy policy;
    private final boolean direct;
    private final int tileSize;
    private QRawMatrixCache indexed;
    private Map<String,Integer> indexes;

    QConditionalSkatSelection(QeQTLAnalysisConfig config, QVariantSetTable definitions) throws IOException {
        this.config = config;
        windows = new QConditionalSkatWindows(definitions, config.getWindowSize() > 0);
        policy = new QSetTestPolicy(config.getSetMinimumMaf(), config.getSetMaximumMaf(),
            config.getSetMinimumMac(), config.getSetMaximumMac(), config.getPredictorMissingPolicy(),
            QSetTestPolicy.FailurePolicy.parse(config.getSetAbsentVariantPolicy(), QSetTestPolicy.FailurePolicy.ERROR),
            QSetTestPolicy.FailurePolicy.parse(config.getSetDegeneratePolicy(), QSetTestPolicy.FailurePolicy.ERROR));
        direct = "direct".equals(config.get("pooled_skat_schedule"));
        tileSize = direct ? 1 : config.getSetBlockSize() == 0 ? 2 : config.getSetBlockSize();
    }

    void run(String trait, String maskHash, CisIndex.Interval cis, double ceiling, QPooledPedigreeModel.Fit baseline,
            double[] maskedResponse, QRawMatrixCache raw, int[] columns, QSetMatrixOperations ops,
            SpectralLinearAlgebra algebra, Writer results, Writer audit) throws Exception {
        run(trait, maskHash, cis, ceiling, baseline, maskedResponse, raw, columns, ops, algebra, results, audit, List.of());
    }

    void run(String trait, String maskHash, CisIndex.Interval cis, double ceiling, QPooledPedigreeModel.Fit baseline,
            double[] maskedResponse, QRawMatrixCache raw, int[] columns, QSetMatrixOperations ops,
            SpectralLinearAlgebra algebra, Writer results, Writer audit, List<QVariantSetTable.SetDefinition> seeds)
            throws Exception {
        if (indexed != raw) {
            String[] ids = raw.indexedRowIds();
            indexes = new HashMap<>();
            for (int i = 0; i < ids.length; i++)
                if (indexes.put(ids[i], i) != null) throw new IOException("Duplicate genotype row: " + ids[i]);
            indexed = raw;
        }
        QPooledConditionalRunner.requireDelimited(trait);
        var panel = windows.panel(cis, config.getConditionalTrans());
        var data = new QConditionalSkatData(raw, columns, indexes, baseline.geometry.mask, policy, ceiling,
            config.getConditionalCacheBytes(), config.getSkatConditioning());
        var state = new Scan(trait, maskHash, ceiling, baseline, maskedResponse, data, ops, algebra, results, audit);
        for (var seed : seeds) state.seed(seed);
        for (Window boundary : panel.boundary()) if (!state.selectedWindows.contains(boundary.set().id()))
            state.emit("boundary", 0, boundary.set().id(), boundary.set().entries().size(), null, null, "straddles-cis-boundary");
        boolean cisComplete = state.stage("cis", panel.cis(), !config.getConditionalTrans());
        if (config.getConditionalTrans()) {
            if (cisComplete) state.stage("trans", panel.trans(), true);
            else state.emit("trans", 0, "", 0, null, null, "blocked-incomplete-cis");
        }
    }

    static void skipped(Writer audit, String trait, String maskHash, double ceiling, int n, String mode, String reason) throws IOException {
        audit.write(String.join("\t", trait, Double.toString(ceiling), "trait", "0", "", Integer.toString(n),
            mode, "", "0", "NA", "NA", "NA", "NA", "NA", "NA", clean(reason), "NA", "NA", "",
            "", "", "", "NA", "NA", maskHash, "NA", "NA") + "\n");
    }

    private record Hit(Flank flank, Test test) {}

    // Include dense dosages already retained for refitting and the current masked window.
    static double workspaceBytes(long rows, int observed, int retained, boolean scoring) {
        double resident = (32.0 + Double.BYTES * (double) observed) * retained;
        double prepare = (128.0 + 64.0 * observed) * rows;
        return resident + prepare + (scoring ? 64.0 * rows * rows : 0.0);
    }

    private final class Scan {
        final String trait, maskHash, mode;
        final double ceiling;
        final double[] y;
        final QPooledPedigreeModel.Fit baseline;
        final QConditionalSkatData data;
        final QSetMatrixOperations ops;
        final SpectralLinearAlgebra algebra;
        final Writer results, audit;
        final List<QConditionalSkatNull.Window> selected = new ArrayList<>();
        final Set<String> selectedIds = new HashSet<>();
        final Set<String> selectedWindows = new LinkedHashSet<>();
        final long workBudget = Runtime.getRuntime().maxMemory()/6;
        String prior = "";
        QConditionalSkatNull fit;
        String variance = "";

        Scan(String trait, String maskHash, double ceiling, QPooledPedigreeModel.Fit baseline,
                double[] y, QConditionalSkatData data, QSetMatrixOperations ops, SpectralLinearAlgebra algebra,
                Writer results, Writer audit) {
            this.trait = trait;
            this.maskHash = maskHash;
            this.ceiling = ceiling;
            this.baseline = baseline;
            this.y = y;
            this.data = data;
            this.ops = ops;
            this.algebra = algebra;
            this.results = results;
            this.audit = audit;
            mode = config.getSkatConditioning();
        }

        void seed(QVariantSetTable.SetDefinition set) throws IOException {
            if (workspaceBytes(set.entries().size(), y.length, selectedIds.size(), false) > workBudget)
                throw new IllegalArgumentException("Prespecified conditional SKAT window " + set.id()
                    + " exceeds the heap workspace budget; increase -Xmx or narrow the conditioning panel");
            var window = new Window(-1, set, List.of());
            Flank flank = data.prepare(List.of(window), selectedIds).get(0);
            if (flank.shared().isEmpty() && flank.added().isEmpty())
                throw new IllegalArgumentException("No retained variants in prespecified conditioning window "
                    + set.id() + " at " + ceiling + " for " + trait);
            emit("seed", selectedWindows.size() + 1, set.id(), set.entries().size(), flank, null,
                flank.added().isEmpty() ? "prespecified-alias" : "prespecified");
            add(flank);
        }

        void add(Flank flank) {
            if (!flank.added().isEmpty()) {
                selected.add(flank.condition());
                selectedIds.addAll(flank.ids());
            }
            selectedWindows.add(flank.window().set().id());
            prior = String.join(";", selectedWindows);
            fit = null;
            variance = "";
        }

        boolean stage(String stage, List<Window> candidates, boolean publish) throws Exception {
            if (!selectedWindows.isEmpty())
                candidates = candidates.stream().filter(w -> !selectedWindows.contains(w.set().id())).toList();
            if (candidates.isEmpty()) {
                emit(stage, 0, "", 0, null, null, "no-candidate-windows");
                return true;
            }
            for (int step = 1; ; step++) {
                if (fit == null) {
                    try {
                        fit = QConditionalSkatNull.fit(mode, baseline, y, selected);
                        variance = fit.variances();
                    } catch (QPooledPedigreeModel.Unestimable e) {
                        if (!config.getSkipUnestimableTraits()) throw e;
                        emit(stage, step, "", 0, null, null, "unestimable-conditional-model: " + clean(e.getMessage()));
                        return false;
                    }
                }
                Hit best = best(stage, step, candidates);
                if (best == null || best.test.p() > config.getConditionalP()) {
                    emit(stage, step, "", 0, null, best == null ? null : best.test, "no-additional-signal");
                    return true;
                }
                if (step > config.getConditionalMaxSignals()) {
                    emit(stage, step, best.flank.window().set().id(), best.flank.window().set().entries().size(),
                        best.flank, best.test, "signal-cap-with-qualifying-window");
                    return false;
                }
                Window winner = best.flank.window();
                emit(stage, step, winner.set().id(), winner.set().entries().size(), best.flank, best.test, "selected");
                if (publish) publish(stage, step, best);
                add(best.flank);
                if (step == candidates.size()) {
                    emit(stage, step + 1, "", 0, null, null, "candidate-windows-exhausted");
                    return true;
                }
            }
        }

        Hit best(String stage, int step, List<Window> candidates) throws Exception {
            Hit best = null;
            int offset = 0;
            while (offset < candidates.size()) {
                List<Window> tile = new ArrayList<>();
                long rows = 0;
                while (tile.size() < tileSize && offset < candidates.size()) {
                    Window w = candidates.get(offset);
                    if (selectedWindows.contains(w.set().id())) { offset++; continue; }
                    long proposed = rows + w.set().entries().size();
                    // Include raw, transformed, rotation/projection buffers and square score/eigen work.
                    double bytes = workspaceBytes(proposed, y.length, selectedIds.size(), true);
                    if (bytes > workBudget) {
                        if (!tile.isEmpty()) break;
                        throw new IllegalArgumentException("Conditional SKAT window " + w.set().id()
                            + " exceeds the heap workspace budget; increase -Xmx or narrow the window");
                    }
                    rows = proposed;
                    tile.add(w);
                    offset++;
                }
                if (tile.isEmpty()) continue;
                var flanks = data.prepare(tile, selectedIds);
                var products = new Products(flanks, fit, ops, !direct);
                for (Flank f : flanks) {
                    var assessment = products.test(f, algebra, fit.responseScale());
                    Test test = assessment.result();
                    String status;
                    if (f.added().isEmpty()) status = f.shared().isEmpty() ? "no-retained-variants" : "no-new-variants";
                    else if (assessment.redundantKernel()) status = "indistinguishable-kernel";
                    else status = test == null ? "zero-conditional-rank" : "tested";
                    boolean degenerateInput = f.shared().isEmpty() && f.added().isEmpty()
                        || selected.isEmpty() && test == null && !assessment.redundantKernel();
                    if (degenerateInput && policy.degenerateSet() == QSetTestPolicy.FailurePolicy.ERROR)
                        throw new IllegalArgumentException("Degenerate conditional SKAT input window "
                            + f.window().set().id() + " at " + ceiling + " for " + trait + ": " + status);
                    emit(stage, step, f.window().set().id(), f.window().set().entries().size(), f, test, status);
                    // Strict inequality preserves definition order on ties, including equal zero tails.
                    if (test != null && (best == null || test.p() < best.test.p())) best = new Hit(f, test);
                }
            }
            return best;
        }

        void publish(String stage, int step, Hit best) throws IOException {
            Flank f = best.flank;
            Test t = best.test;
            results.write(String.join(",", csv(f.window().set().id()), csv(trait), stage, str(step), str(ceiling),
                str(y.length), mode, csv(prior), str(f.shared().size()), str(f.added().size()), str(f.carriers()),
                str(t.rank()), str(fit.rank()), str(t.statistic()), str(t.p()), str(Math.log10(t.p())),
                csv(t.method()), csv(String.join(";", f.ids())), maskHash, str(fixedRank()), str(y.length - fixedRank())) + "\n");
        }

        int fixedRank() { return baseline.geometry.p + fit.rank(); }

        void emit(String stage, int step, String set, int requested, Flank f, Test test, String status) throws IOException {
            audit.write(String.join("\t", trait, str(ceiling), stage, str(step), set, str(y.length), mode, prior,
                str(requested), f == null ? "NA" : str(f.absent()), f == null ? "NA" : str(f.shared().size()),
                f == null ? "NA" : str(f.added().size()), f == null ? "NA" : str(f.carriers()),
                test == null ? (f == null || stage.equals("seed") || status.equals("indistinguishable-kernel") ? "NA" : "0") : str(test.rank()), fit == null ? "NA" : str(fit.rank()),
                status, test == null ? "NA" : str(test.statistic()), test == null ? "NA" : str(test.p()),
                test == null ? "" : test.method(), f == null ? "" : String.join(";", f.shared()),
                f == null ? "" : String.join(";", f.ids()), variance, fit == null ? "NA" : str(fit.logLik()),
                fit == null ? "NA" : str(fit.maximumScore()), maskHash, fit == null ? "NA" : str(fixedRank()),
                fit == null ? "NA" : str(y.length - fixedRank())) + "\n");
        }
    }

    private static String clean(String s) { return s.replace('\t',' ').replace('\r',' ').replace('\n',' '); }
    private static String csv(String s) { return "\"" + s.replace("\"", "\"\"") + "\""; }
    private static String str(int i) { return Integer.toString(i); }
    private static String str(double d) { return Double.toString(d); }
}
