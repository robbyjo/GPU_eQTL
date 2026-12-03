/*
 * Copyright 2026 Roby Joehanes
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, version 3 of the License.
 */
package gov.nih.eqtl;

import java.io.BufferedInputStream;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.channels.FileChannel;
import java.nio.channels.OverlappingFileLockException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.nio.file.StandardOpenOption;
import java.nio.file.attribute.BasicFileAttributes;
import java.nio.file.attribute.FileTime;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.time.Instant;
import java.time.ZoneOffset;
import java.time.format.DateTimeFormatter;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HexFormat;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/** Read-only cache inventory and conservative, recoverable stale-artifact pruning. */
final class QCacheManager {
    record Options(Path root, Path report, boolean prune, boolean apply, int olderThanDays) { }
    record Summary(long files, long bytes, long candidates, long candidateBytes,
        long moved, long movedBytes, long locked) { }
    private record Entry(Path path, String type, long bytes, FileTime modified,
        String sha256, String integrity, String action) { }

    private static final DateTimeFormatter TRASH_STAMP = DateTimeFormatter
        .ofPattern("uuuuMMdd-HHmmss'Z'").withZone(ZoneOffset.UTC);

    private static final String REPORT_HEADER = "type\tpath\tbytes\tmodified_utc\tsha256\tintegrity\taction";
    private static final Pattern TEMPORARY_CACHE = Pattern.compile(
        "(.*\\.(?:qcache|qraw(?:\\.idx)?|qmiss|qpvs))\\d+\\.partial", Pattern.CASE_INSENSITIVE);
    private static final Pattern ROTATION_CACHE = Pattern.compile(
        ".*-([0-9a-f]{64})\\.qraw", Pattern.CASE_INSENSITIVE);

    private QCacheManager() { }

    static Summary run(Options options) throws IOException {
        if (options == null || options.root() == null)
            throw new IllegalArgumentException("--cache-dir is required for cache operations");
        Path root = options.root().toAbsolutePath().normalize();
        if (!Files.isDirectory(root, LinkOption.NOFOLLOW_LINKS))
            throw new IllegalArgumentException("Cache directory does not exist: " + root);
        if (options.apply() && !options.prune())
            throw new IllegalArgumentException("--apply-cache-prune requires --prune-cache");
        if (options.prune() && options.olderThanDays() < 1)
            throw new IllegalArgumentException("--prune-cache requires --prune-cache-older-than-days of at least 1");
        Instant cutoff = options.prune() ? Instant.now().minusSeconds(
            Math.multiplyExact((long) options.olderThanDays(), 24L * 60 * 60)) : Instant.MIN;
        Path trashRoot = root.resolve(".trash");
        Path trash = null;
        Path report = options.report() == null ? root.resolve("cache-inventory.tsv")
            : options.report().toAbsolutePath().normalize();
        if (report.startsWith(trashRoot) || !classify(report).equals("other"))
            throw new IllegalArgumentException("Cache report would overwrite a cache or checkpoint artifact: " + report);
        if (Files.exists(report, LinkOption.NOFOLLOW_LINKS)) {
            if (!Files.isRegularFile(report, LinkOption.NOFOLLOW_LINKS))
                throw new IOException("Expected a regular cache inventory file: " + report);
            try (InputStream input = Files.newInputStream(report)) {
                // Read only the header so an accidentally selected binary file or long line is bounded.
                byte[] header = REPORT_HEADER.getBytes(StandardCharsets.UTF_8);
                if (!java.util.Arrays.equals(header, input.readNBytes(header.length))
                    || "\r\n".indexOf(input.read()) < 0)
                    throw new IOException("Existing cache report path is not an inventory: " + report);
            }
        }
        List<Path> files;
        try (var stream = Files.walk(root)) {
            files = stream.filter(path -> Files.isRegularFile(path, LinkOption.NOFOLLOW_LINKS))
                .filter(path -> !path.startsWith(trashRoot) && !path.equals(report))
                .sorted(Comparator.comparing(path -> root.relativize(path).toString()))
                .toList();
        }
        byte[] hashBuffer = new byte[64 * 1024];
        List<Entry> entries = new ArrayList<>();
        long bytes = 0, candidates = 0, candidateBytes = 0, moved = 0, movedBytes = 0, locked = 0;
        for (Path path : files) {
            BasicFileAttributes original = Files.readAttributes(path, BasicFileAttributes.class, LinkOption.NOFOLLOW_LINKS);
            long size = original.size();
            bytes = Math.addExact(bytes, size);
            FileTime modified = original.lastModifiedTime();
            String type = classify(path);
            String digest = "";
            String integrity = "not-cache-artifact";
            if (isPrunable(type)) {
                try {
                    digest = sha256(path, hashBuffer);
                    integrity = size == 0 ? "empty" : "readable-sha256";
                } catch (IOException error) {
                    integrity = "unreadable:" + oneLine(error.getMessage());
                }
            }
            String action = "keep";
            boolean stale = options.prune() && isPrunable(type)
                && !modified.toInstant().isAfter(cutoff);
            if (stale) {
                candidates++;
                candidateBytes = Math.addExact(candidateBytes, size);
                try (LockScope scope = new LockScope()) {
                    if (!scope.acquire(root, path)) {
                        action = "skip-active-lock";
                        locked++;
                    } else if (!integrity.equals("readable-sha256")) {
                        action = "skip-integrity-" + integrity;
                    } else if (!unchanged(path, original)) {
                        action = "skip-changed-during-inspection";
                    } else if (!options.apply()) {
                        action = "would-move-to-trash";
                    } else {
                        if (trash == null) {
                            Files.createDirectories(trashRoot);
                            if (!Files.isDirectory(trashRoot, LinkOption.NOFOLLOW_LINKS))
                                throw new IOException("Cache trash must be a directory inside the cache: " + trashRoot);
                            trash = Files.createTempDirectory(trashRoot, TRASH_STAMP.format(Instant.now()) + "-");
                        }
                        Path relative = root.relativize(path);
                        Path destination = trash.resolve(relative).normalize();
                        requireInside(root, path);
                        requireInside(trash, destination);
                        if (destination.getParent() != null) Files.createDirectories(destination.getParent());
                        Files.move(path, destination, StandardCopyOption.ATOMIC_MOVE);
                        action = "moved-to-trash:" + root.relativize(destination);
                        moved++;
                        movedBytes = Math.addExact(movedBytes, size);
                    }
                }
            }
            entries.add(new Entry(root.relativize(path), type, size, modified,
                digest, integrity, action));
        }
        writeReport(report, entries);
        Map<String, long[]> totals = new LinkedHashMap<>();
        for (Entry entry : entries) {
            long[] total = totals.computeIfAbsent(entry.type(), ignored -> new long[2]);
            total[0]++; total[1] = Math.addExact(total[1], entry.bytes());
        }
        System.out.println("Cache root: " + root);
        for (Map.Entry<String, long[]> total : totals.entrySet())
            System.out.println("  " + total.getKey() + ": " + total.getValue()[0]
                + " file(s), " + humanBytes(total.getValue()[1]));
        System.out.println("Cache inventory: " + report);
        if (options.prune())
            System.out.println("Stale prune: candidates=" + candidates + " ("
                + humanBytes(candidateBytes) + "), active-lock skips=" + locked
                + (options.apply() ? ", moved=" + moved + " (" + humanBytes(movedBytes)
                    + ")" + (trash == null ? "" : " to " + trash) : ", dry-run; use --apply-cache-prune to move candidates"));
        return new Summary(files.size(), bytes, candidates, candidateBytes, moved, movedBytes, locked);
    }

    private static void writeReport(Path report, List<Entry> entries) throws IOException {
        if (report.getParent() != null) Files.createDirectories(report.getParent());
        Path temporary = Files.createTempFile(report.getParent(), ".inventory-", ".partial");
        try {
            try (BufferedWriter writer = Files.newBufferedWriter(temporary, StandardCharsets.UTF_8)) {
                writer.write(REPORT_HEADER); writer.write('\n');
                for (Entry entry : entries) {
                    writer.write(entry.type()); writer.write('\t');
                    writer.write(entry.path().toString()); writer.write('\t');
                    writer.write(Long.toString(entry.bytes())); writer.write('\t');
                    writer.write(entry.modified().toInstant().toString()); writer.write('\t');
                    writer.write(entry.sha256()); writer.write('\t');
                    writer.write(entry.integrity()); writer.write('\t');
                    writer.write(entry.action()); writer.newLine();
                }
            }
            QAnalysisCheckpoint.moveAtomically(temporary, report);
        } finally {
            Files.deleteIfExists(temporary);
        }
    }

    private static String classify(Path path) {
        String name = path.getFileName().toString().toLowerCase(Locale.ROOT);
        if (name.endsWith(".lock") || name.equals("lock")) return "lock";
        if (name.endsWith(".qcache")) return "prepared-matrix";
        if (name.endsWith(".qraw") || name.endsWith(".qraw.idx")) return "aligned-raw";
        if (name.endsWith(".qmiss")) return "missingness";
        if (name.endsWith(".qpvs")) return "pattern-variant-statistics";
        if (TEMPORARY_CACHE.matcher(name).matches()) return "partial-cache";
        if (name.endsWith(".partial") || name.endsWith(".part")) return "unclassified-part";
        return "other";
    }

    private static boolean isPrunable(String type) {
        return !(type.equals("other") || type.equals("lock") || type.equals("unclassified-part"));
    }

    private static boolean unchanged(Path path, BasicFileAttributes original) throws IOException {
        if (!Files.isRegularFile(path, LinkOption.NOFOLLOW_LINKS)) return false;
        BasicFileAttributes current = Files.readAttributes(path, BasicFileAttributes.class, LinkOption.NOFOLLOW_LINKS);
        return original.size() == current.size() && original.lastModifiedTime().equals(current.lastModifiedTime())
            && Objects.equals(original.fileKey(), current.fileKey());
    }

    /** Retain all established ownership locks until the prune decision and move have finished. */
    private static final class LockScope implements AutoCloseable {
        private final List<FileChannel> channels = new ArrayList<>();

        boolean acquire(Path root, Path candidate) {
            String name = candidate.getFileName().toString();
            Set<Path> lockPaths = new LinkedHashSet<>();
            lockPaths.add(candidate.resolveSibling(name + ".lock"));
            Matcher temporary = TEMPORARY_CACHE.matcher(name);
            if (temporary.matches()) {
                name = temporary.group(1);
                lockPaths.add(candidate.resolveSibling(name + ".lock"));
            }
            if (name.toLowerCase(Locale.ROOT).endsWith(".qraw.idx")) {
                name = name.substring(0, name.length() - ".idx".length());
                lockPaths.add(candidate.resolveSibling(name + ".lock"));
            }
            Matcher rotated = ROTATION_CACHE.matcher(name);
            if (rotated.matches()) lockPaths.add(candidate.resolveSibling(rotated.group(1) + ".lock"));
            for (Path parent = candidate.getParent(); parent != null && parent.startsWith(root); parent = parent.getParent()) {
                lockPaths.add(parent.resolve(".lock"));
                lockPaths.add(parent.resolve("lock"));
            }
            for (Path lockPath : lockPaths) {
                if (Files.notExists(lockPath, LinkOption.NOFOLLOW_LINKS)) continue;
                try {
                    FileChannel channel = FileChannel.open(lockPath, StandardOpenOption.WRITE, LinkOption.NOFOLLOW_LINKS);
                    channels.add(channel);
                    if (channel.tryLock() == null) return false;
                } catch (OverlappingFileLockException | IOException unavailable) {
                    return false;
                }
            }
            return true;
        }

        @Override public void close() throws IOException {
            IOException failure = null;
            for (FileChannel channel : channels) {
                try {
                    channel.close();
                } catch (IOException e) {
                    if (failure == null) failure = e;
                    else failure.addSuppressed(e);
                }
            }
            if (failure != null) throw failure;
        }
    }

    private static String sha256(Path path, byte[] buffer) throws IOException {
        MessageDigest digest;
        try {
            digest = MessageDigest.getInstance("SHA-256");
        } catch (NoSuchAlgorithmException error) {
            throw new IllegalStateException(error);
        }
        try (InputStream input = new BufferedInputStream(Files.newInputStream(path))) {
            for (int count; (count = input.read(buffer)) >= 0; )
                if (count > 0) digest.update(buffer, 0, count);
        }
        return HexFormat.of().formatHex(digest.digest());
    }

    private static void requireInside(Path root, Path path) {
        if (!path.toAbsolutePath().normalize().startsWith(root.toAbsolutePath().normalize()))
            throw new IllegalArgumentException("Cache operation escaped its validated root: " + path);
    }

    private static String humanBytes(long bytes) {
        if (bytes < 1024) return bytes + " B";
        return String.format(Locale.ROOT, "%.2f MiB", bytes / (1024.0 * 1024));
    }

    private static String oneLine(String value) {
        return value == null ? "unknown" : value.replace('\t', ' ').replace('\r', ' ').replace('\n', ' ');
    }
}
