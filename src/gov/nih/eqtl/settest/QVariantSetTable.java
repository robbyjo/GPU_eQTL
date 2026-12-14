/*
 * Copyright 2026 Roby Joehanes
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, version 3 of the License.
 */
package gov.nih.eqtl.settest;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.HexFormat;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

import gov.nih.eqtl.io.QGenomicRegions;
import gov.nih.eqtl.io.QGenomicRegions.QueryInterval;
import gov.nih.eqtl.io.QMatrixRowSource;
import gov.nih.eqtl.io.QMatrixRowSource.Block;
import gov.nih.eqtl.io.QRawMatrixCache;

/**
 * Deterministic explicit variant-to-set membership and effect-allele definitions.
 * Input is tab-separated with required columns SET_ID, VARIANT_ID, REF, ALT, and
 * EFFECT_ALLELE, plus an optional positive WEIGHT column.
 */
public final class QVariantSetTable {
    public record Entry(String setId, String variantId, String ref, String alt,
        String effectAllele, double weight, int sourceLine) {
        public Entry {
            setId = requireIdentifier(setId, "set ID", sourceLine);
            variantId = requireIdentifier(variantId, "variant ID", sourceLine);
            ref = normalizeAllele(ref, "REF", sourceLine);
            alt = normalizeAllele(alt, "ALT", sourceLine);
            effectAllele = normalizeAllele(effectAllele, "effect allele", sourceLine);
            if (ref.equals(alt))
                throw new IllegalArgumentException("REF and ALT are identical at set-definition line "
                    + sourceLine);
            if (!effectAllele.equals(ref) && !effectAllele.equals(alt))
                throw new IllegalArgumentException("Effect allele " + effectAllele
                    + " is neither REF nor ALT at set-definition line " + sourceLine);
            if (!(weight > 0) || !Double.isFinite(weight))
                throw new IllegalArgumentException("Variant weight must be finite and positive at "
                    + "set-definition line " + sourceLine);
        }

        public boolean effectIsAlt() {
            return effectAllele.equals(alt);
        }

        public void requireExactAlleles(String sourceRef, String sourceAlt) {
            String normalizedRef = normalizeAllele(sourceRef, "source REF", sourceLine);
            String normalizedAlt = normalizeAllele(sourceAlt, "source ALT", sourceLine);
            if (!ref.equals(normalizedRef) || !alt.equals(normalizedAlt))
                throw new IllegalArgumentException("Allele mismatch for variant '" + variantId
                    + "' in set '" + setId + "': definition " + ref + "/" + alt
                    + ", source " + normalizedRef + "/" + normalizedAlt
                    + ". Strand flips and implicit allele swaps are not enabled.");
        }
    }

    public record SetDefinition(String id, List<Entry> entries) {
        public SetDefinition {
            entries = List.copyOf(entries);
            if (id == null || id.isBlank())
                throw new IllegalArgumentException("A variant set must have an ID");
        }
    }

    private static final List<String> REQUIRED_COLUMNS = List.of(
        "SET_ID", "VARIANT_ID", "REF", "ALT", "EFFECT_ALLELE");

    private final Path source;
    private final List<SetDefinition> sets;
    private final String signature;
    private final Map<String, List<QueryInterval>> intervals;

    private QVariantSetTable(Path source, List<SetDefinition> sets, String signature) {
        this(source, sets, signature, Map.of());
    }

    private QVariantSetTable(Path source, List<SetDefinition> sets, String signature,
            Map<String, List<QueryInterval>> intervals) {
        this.source = source;
        this.sets = List.copyOf(sets);
        this.signature = signature;
        this.intervals = intervals;
    }

    public static QVariantSetTable load(Path path) throws IOException {
        if (path == null)
            throw new IllegalArgumentException("Variant-set file is required");
        Path normalized = path.toAbsolutePath().normalize();
        if (!Files.isRegularFile(normalized))
            throw new IOException("Variant-set file does not exist: " + normalized);
        LinkedHashMap<String, List<Entry>> bySet = new LinkedHashMap<>();
        Set<String> seenMemberships = new LinkedHashSet<>();
        int[] columns = null;
        boolean weightColumn = false;
        try (BufferedReader reader = Files.newBufferedReader(normalized, StandardCharsets.UTF_8)) {
            String line;
            int lineNumber = 0;
            while ((line = reader.readLine()) != null) {
                lineNumber++;
                if (line.isBlank() || line.stripLeading().startsWith("#"))
                    continue;
                String[] fields = line.split("\\t", -1);
                if (columns == null) {
                    columns = parseHeader(fields, normalized, lineNumber);
                    weightColumn = columns[5] >= 0;
                    continue;
                }
                int requiredWidth = 0;
                for (int column : columns)
                    requiredWidth = Math.max(requiredWidth, column + 1);
                if (fields.length < requiredWidth)
                    throw new IOException("Variant-set file " + normalized + " line " + lineNumber
                        + " has " + fields.length + " fields; expected at least " + requiredWidth);
                double weight = 1.0;
                if (weightColumn && !fields[columns[5]].isBlank()) {
                    try {
                        weight = Double.parseDouble(fields[columns[5]].trim());
                    } catch (NumberFormatException e) {
                        throw new IOException("Invalid WEIGHT at " + normalized + " line "
                            + lineNumber, e);
                    }
                }
                Entry entry;
                try {
                    entry = new Entry(fields[columns[0]], fields[columns[1]], fields[columns[2]],
                        fields[columns[3]], fields[columns[4]], weight, lineNumber);
                } catch (IllegalArgumentException e) {
                    throw new IOException("Invalid variant-set row in " + normalized + " line "
                        + lineNumber + ": " + e.getMessage(), e);
                }
                String membership = entry.setId() + "\u0000" + entry.variantId();
                if (!seenMemberships.add(membership))
                    throw new IOException("Duplicate variant '" + entry.variantId() + "' in set '"
                        + entry.setId() + "' at " + normalized + " line " + lineNumber);
                bySet.computeIfAbsent(entry.setId(), ignored -> new ArrayList<>()).add(entry);
            }
        }
        if (columns == null)
            throw new IOException("Variant-set file has no header: " + normalized);
        if (bySet.isEmpty())
            throw new IOException("Variant-set file has no data rows: " + normalized);
        List<SetDefinition> sets = new ArrayList<>(bySet.size());
        for (Map.Entry<String, List<Entry>> entry : bySet.entrySet())
            sets.add(new SetDefinition(entry.getKey(), entry.getValue()));
        return new QVariantSetTable(normalized, sets, signature(sets));
    }

    /** Adapt the aligned VCF/BCF QC region memberships to exact ALT-effect definitions. */
    public static QVariantSetTable fromVariantQc(Path path, List<String> regionSetIds)
        throws IOException {
        return fromVariantQc(path, regionSetIds, Map.of());
    }

    /** Carries declared extents through QC, including intervals without surviving variants. */
    public static QVariantSetTable fromIndexedRegions(Path path, QGenomicRegions regions) throws IOException {
        return fromVariantQc(path, regions.setIds(), regions.setIntervals());
    }

    private static QVariantSetTable fromVariantQc(Path path, List<String> regionSetIds,
            Map<String, List<QueryInterval>> intervals) throws IOException {
        if (path == null || regionSetIds == null || regionSetIds.isEmpty())
            throw new IllegalArgumentException("Variant QC and declared region-set IDs are required");
        Path normalized = path.toAbsolutePath().normalize();
        LinkedHashMap<String, List<Entry>> bySet = new LinkedHashMap<>();
        for (String setId : regionSetIds) {
            if (setId == null || setId.isBlank())
                throw new IOException("A declared region set has a blank ID");
            bySet.putIfAbsent(setId, new ArrayList<>());
        }
        try (BufferedReader reader = Files.newBufferedReader(normalized, StandardCharsets.UTF_8)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Variant QC file is empty: " + normalized);
            String[] names = header.split("\\t", -1);
            Map<String, Integer> columns = new LinkedHashMap<>();
            for (int i = 0; i < names.length; i++)
                columns.put(names[i].trim().toLowerCase(Locale.ROOT), i);
            int variant = requiredQcColumn(columns, "variant_id", normalized);
            int ref = requiredQcColumn(columns, "ref", normalized);
            int alt = requiredQcColumn(columns, "alt", normalized);
            int included = requiredQcColumn(columns, "included", normalized);
            int memberships = requiredQcColumn(columns, "region_sets", normalized);
            String line;
            int lineNumber = 1;
            while ((line = reader.readLine()) != null) {
                lineNumber++;
                if (line.isBlank()) continue;
                String[] fields = line.split("\\t", -1);
                int width = Math.max(Math.max(variant, ref), Math.max(alt,
                    Math.max(included, memberships))) + 1;
                if (fields.length < width)
                    throw new IOException("Variant QC line " + lineNumber + " is truncated");
                if (!Boolean.parseBoolean(fields[included]) || fields[memberships].equals("."))
                    continue;
                for (String setId : fields[memberships].split(";", -1)) {
                    List<Entry> entries = bySet.get(setId);
                    if (entries == null)
                        throw new IOException("Variant QC names undeclared region set '" + setId + "'");
                    entries.add(new Entry(setId, fields[variant], fields[ref], fields[alt],
                        fields[alt], 1.0, lineNumber));
                }
            }
        }
        List<SetDefinition> sets = new ArrayList<>();
        for (Map.Entry<String, List<Entry>> set : bySet.entrySet())
            sets.add(new SetDefinition(set.getKey(), set.getValue()));
        return new QVariantSetTable(normalized, sets, signature(sets), intervals);
    }

    /**
     * Build unit-weight ALT-effect sets on a chromosome-local, one-based sliding grid.
     * Grid starts are {@code 1 + k * stride}; only windows containing a source variant
     * are emitted. Variant identifiers must encode CHROM:POS:REF:ALT.
     */
    public static QVariantSetTable fromSlidingWindows(QMatrixRowSource source,
        int[] columnOrder, int windowSize, int stride, int blockRows) throws IOException {
        if (source == null || columnOrder == null)
            throw new IllegalArgumentException("A variant source and aligned columns are required");
        if (blockRows < 1)
            throw new IllegalArgumentException("Sliding-window scan block size must be positive");
        SlidingGrid grid = new SlidingGrid(windowSize, stride);
        Set<String> seenVariants = new HashSet<>();
        try (QMatrixRowSource.BlockReader reader = source.open(columnOrder)) {
            Block block;
            while ((block = reader.readBlock(blockRows)) != null) {
                for (int row = 0; row < block.rowCount(); row++) {
                    String variantId = block.rowIds()[row];
                    if (!seenVariants.add(variantId))
                        throw new IOException("Duplicate aligned variant ID '" + variantId + "'");
                    grid.add(variantId, block.rowOffset() + row);
                }
            }
        }
        return grid.table(source);
    }

    /** The raw-cache row index already validates ID uniqueness and preserves the original row order. */
    public static QVariantSetTable fromIndexedSlidingWindows(QRawMatrixCache source,
            int windowSize, int stride) throws IOException {
        SlidingGrid grid = new SlidingGrid(windowSize, stride);
        String[] ids = source.indexedRowIds();
        for (int row = 0; row < ids.length; row++)
            grid.add(ids[row], row);
        return grid.table(source);
    }

    private static final class SlidingGrid {
        private final LinkedHashMap<String, TreeMap<Long, List<Entry>>> byContig = new LinkedHashMap<>();
        private final int size;
        private final int stride;

        SlidingGrid(int size, int stride) {
            if (size < 1 || stride < 1)
                throw new IllegalArgumentException("Sliding-window size and stride must be positive");
            if (stride > size)
                throw new IllegalArgumentException("Sliding-window stride must not exceed window size");
            this.size = size;
            this.stride = stride;
        }

        void add(String variantId, long row) {
            VariantCoordinate variant = VariantCoordinate.parse(variantId);
            TreeMap<Long, List<Entry>> windows = byContig.computeIfAbsent(variant.contig(), ignored -> new TreeMap<>());
            long first = variant.position() <= size ? 0 : divideCeiling(variant.position() - size, stride);
            long last = (variant.position() - 1) / stride;
            int sourceLine = (int) Math.min(Integer.MAX_VALUE, row + 2);
            for (long index = first; index <= last; index++) {
                long start = 1 + index * (long) stride;
                List<Entry> entries = windows.computeIfAbsent(start, ignored -> new ArrayList<>());
                String setId = entries.isEmpty() ? variant.contig() + ":" + start + "-" + (start + size - 1L)
                    : entries.get(0).setId();
                entries.add(new Entry(setId, variantId, variant.ref(), variant.alt(), variant.alt(), 1.0, sourceLine));
            }
        }

        QVariantSetTable table(QMatrixRowSource source) throws IOException {
            List<SetDefinition> sets = new ArrayList<>();
            for (TreeMap<Long, List<Entry>> windows : byContig.values())
                for (List<Entry> entries : windows.values())
                    sets.add(new SetDefinition(entries.get(0).setId(), entries));
            if (sets.isEmpty())
                throw new IOException("Sliding-window variant source has no rows");
            Path path = source.metadata().path().toAbsolutePath().normalize();
            return new QVariantSetTable(path, sets, signature(sets));
        }
    }

    public Path source() { return source; }
    public List<SetDefinition> sets() { return sets; }
    public Map<String, List<QueryInterval>> intervals() { return intervals; }
    public String signature() { return signature; }

    public QVariantSetTable subset(int fromInclusive, int toExclusive) {
        if (fromInclusive < 0 || toExclusive > sets.size() || fromInclusive >= toExclusive)
            throw new IllegalArgumentException("Invalid variant-set subset");
        List<SetDefinition> selected = sets.subList(fromInclusive, toExclusive);
        if (intervals.isEmpty())
            return new QVariantSetTable(source, selected, signature(selected));
        Map<String, List<QueryInterval>> selectedIntervals = new LinkedHashMap<>();
        for (SetDefinition set : selected)
            selectedIntervals.put(set.id(), intervals.get(set.id()));
        return new QVariantSetTable(source, selected, signature(selected),
            java.util.Collections.unmodifiableMap(selectedIntervals));
    }

    private record VariantCoordinate(String contig, long position, String ref, String alt) {
        private static VariantCoordinate parse(String id) {
            String[] fields = id == null ? new String[0] : id.split(":", -1);
            if (fields.length < 4 || fields[0].isBlank() || fields[1].isBlank()
                || fields[2].isBlank() || fields[3].isBlank())
                throw new IllegalArgumentException("Sliding-window source variant ID '" + id
                    + "' must encode CHROM:POS:REF:ALT");
            long position;
            try {
                position = Long.parseLong(fields[1]);
            } catch (NumberFormatException e) {
                throw new IllegalArgumentException("Sliding-window source variant ID '" + id
                    + "' has an invalid POS", e);
            }
            if (position < 1 || position > Integer.MAX_VALUE)
                throw new IllegalArgumentException("Sliding-window source variant ID '" + id
                    + "' has POS outside the supported one-based coordinate range");
            return new VariantCoordinate(fields[0].trim(), position, fields[2], fields[3]);
        }
    }

    private static long divideCeiling(long numerator, long denominator) {
        return (numerator + denominator - 1) / denominator;
    }

    private static int[] parseHeader(String[] fields, Path path, int lineNumber)
        throws IOException {
        Map<String, Integer> indices = new LinkedHashMap<>();
        for (int i = 0; i < fields.length; i++) {
            String name = fields[i].trim().toUpperCase(Locale.ROOT);
            if (!name.isEmpty() && indices.putIfAbsent(name, i) != null)
                throw new IOException("Duplicate column '" + name + "' in " + path
                    + " line " + lineNumber);
        }
        int[] columns = new int[6];
        for (int i = 0; i < REQUIRED_COLUMNS.size(); i++) {
            Integer column = indices.get(REQUIRED_COLUMNS.get(i));
            if (column == null)
                throw new IOException("Variant-set header in " + path + " is missing "
                    + REQUIRED_COLUMNS.get(i));
            columns[i] = column;
        }
        columns[5] = indices.getOrDefault("WEIGHT", -1);
        return columns;
    }

    private static int requiredQcColumn(Map<String, Integer> columns, String name, Path path)
        throws IOException {
        Integer column = columns.get(name);
        if (column == null) throw new IOException("Variant QC file " + path
            + " is missing column " + name);
        return column;
    }

    private static String requireIdentifier(String value, String kind, int line) {
        if (value == null || value.isBlank() || value.indexOf('\t') >= 0
            || value.indexOf(';') >= 0 || value.indexOf(',') >= 0)
            throw new IllegalArgumentException(kind + " is blank or contains a reserved delimiter at "
                + "set-definition line " + line);
        return value.trim();
    }

    private static String normalizeAllele(String value, String kind, int line) {
        if (value == null || value.isBlank() || value.indexOf(',') >= 0)
            throw new IllegalArgumentException(kind + " is blank or multiallelic at "
                + "set-definition line " + line);
        return value.trim().toUpperCase(Locale.ROOT);
    }

    private static String signature(List<SetDefinition> sets) {
        try {
            MessageDigest digest = MessageDigest.getInstance("SHA-256");
            digest.update("gpu-eqtl-variant-sets-v1".getBytes(StandardCharsets.UTF_8));
            for (SetDefinition set : sets) {
                update(digest, set.id());
                for (Entry entry : set.entries()) {
                    update(digest, entry.variantId());
                    update(digest, entry.ref());
                    update(digest, entry.alt());
                    update(digest, entry.effectAllele());
                    update(digest, Long.toString(Double.doubleToLongBits(entry.weight())));
                }
            }
            return HexFormat.of().formatHex(digest.digest());
        } catch (NoSuchAlgorithmException e) {
            throw new IllegalStateException("SHA-256 is unavailable", e);
        }
    }

    private static void update(MessageDigest digest, String value) {
        digest.update((byte) 0);
        digest.update(value.getBytes(StandardCharsets.UTF_8));
    }
}
