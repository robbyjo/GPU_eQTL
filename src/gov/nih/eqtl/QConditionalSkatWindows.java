/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import gov.nih.eqtl.QPooledScoreRunner.CisIndex;
import gov.nih.eqtl.settest.QVariantSetTable;
import gov.nih.eqtl.settest.QVariantSetTable.SetDefinition;
import java.io.IOException;
import java.util.*;

/** Index declared window coordinates once; query all intersections in definition order on each trait. */
final class QConditionalSkatWindows {
    record Window(int order, SetDefinition set, List<CisIndex.Interval> bounds) {}
    record Panel(List<Window> cis, List<Window> trans, List<Window> boundary) {}
    private record Span(long start, long end, int window) {}
    private final List<Window> windows = new ArrayList<>();
    private final Map<String, Chromosome> chromosomes = new HashMap<>();

    private static final class Chromosome {
        final List<Span> spans;
        final long[] maxEnd;
        Chromosome(List<Span> spans) {
            this.spans = spans;
            spans.sort(Comparator.comparingLong(Span::start));
            maxEnd = new long[spans.size()];
            long maximum = 0;
            for (int i = 0; i < spans.size(); i++) maxEnd[i] = maximum = Math.max(maximum, spans.get(i).end);
        }
        void intersect(long start, long end, BitSet result) {
            int left = 0, right = maxEnd.length;
            while (left < right) {
                int middle = (left + right) >>> 1;
                if (maxEnd[middle] < start) left = middle + 1;
                else right = middle;
            }
            for (int i = left; i < spans.size() && spans.get(i).start <= end; i++)
                if (spans.get(i).end >= start) result.set(spans.get(i).window);
        }
    }

    QConditionalSkatWindows(QVariantSetTable table, boolean sliding) throws IOException {
        Map<String, List<Span>> spans = new HashMap<>();
        for (SetDefinition set : table.sets()) {
            QPooledConditionalRunner.requireDelimited(set.id());
            List<CisIndex.Interval> bounds = new ArrayList<>();
            var declared = table.intervals().get(set.id());
            if (declared != null) {
                for (var i : declared) bounds.add(new CisIndex.Interval(CisIndex.chrom(i.contig()), i.start(), i.end()));
            } else if (sliding) {
                int colon = set.id().lastIndexOf(':'), dash = set.id().indexOf('-', colon + 1);
                bounds.add(new CisIndex.Interval(CisIndex.chrom(set.id().substring(0, colon)),
                    Long.parseLong(set.id().substring(colon + 1, dash)), Long.parseLong(set.id().substring(dash + 1))));
            }
            Map<String, long[]> extent = new LinkedHashMap<>();
            for (var e : set.entries()) {
                QPooledConditionalRunner.requireDelimited(e.variantId());
                String[] parts = e.variantId().split(":", 5);
                if (parts.length < 4) throw new IllegalArgumentException("Expected CHROM:POS:REF:ALT for " + e.variantId());
                e.requireExactAlleles(parts[2], parts[3]);
                if (declared == null && !sliding) {
                    long pos = Long.parseLong(parts[1]);
                    if (pos <= 0) throw new IllegalArgumentException("Invalid position in " + e.variantId());
                    long[] range = extent.computeIfAbsent(CisIndex.chrom(parts[0]), k -> new long[]{pos, pos});
                    range[0] = Math.min(range[0], pos);
                    range[1] = Math.max(range[1], pos);
                }
            }
            extent.forEach((chrom, range) -> bounds.add(new CisIndex.Interval(chrom, range[0], range[1])));
            if (bounds.isEmpty()) throw new IllegalArgumentException("No genomic coordinates for window " + set.id());
            int order = windows.size();
            for (var b : bounds) spans.computeIfAbsent(b.chromosome(), k -> new ArrayList<>()).add(new Span(b.start(), b.end(), order));
            windows.add(new Window(order, set, List.copyOf(bounds)));
        }
        spans.forEach((chrom, intervals) -> chromosomes.put(chrom, new Chromosome(intervals)));
    }

    Panel panel(CisIndex.Interval region, boolean transRequested) {
        BitSet hits = new BitSet();
        Chromosome chr = chromosomes.get(region.chromosome());
        if (chr != null) chr.intersect(region.start(), region.end(), hits);
        List<Window> cis = new ArrayList<>(), boundary = new ArrayList<>(), trans = new ArrayList<>();
        for (int i = hits.nextSetBit(0); i >= 0; i = hits.nextSetBit(i + 1)) {
            Window w = windows.get(i);
            boolean inside = w.bounds.stream().allMatch(b -> b.chromosome().equals(region.chromosome())
                && b.start() >= region.start() && b.end() <= region.end());
            (inside ? cis : boundary).add(w);
        }
        if (transRequested) for (int i = hits.nextClearBit(0); i < windows.size(); i = hits.nextClearBit(i + 1))
            trans.add(windows.get(i));
        return new Panel(cis, trans, boundary);
    }
}
