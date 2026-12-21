/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import java.io.*;
import java.nio.channels.FileChannel;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import java.util.zip.*;

/** Immutable, checksummed storage for the parts of a fully committed checkpoint. */
final class QCheckpointArchive {
    static final String NAME = "parts.zip";
    private static final String METADATA = "packed.properties";
    private static final String FORMAT = "gpu-eqtl-packed-checkpoint-parts-v1";
    private final Path path;
    private final String signature;
    private final int count;
    private final Map<Integer, String> hashes;

    private QCheckpointArchive(Path path, String signature, int count, Map<Integer, String> hashes) {
        this.path = path; this.signature = signature; this.count = count; this.hashes = Map.copyOf(hashes);
    }

    static String partName(int block) { return String.format("block-%08d.part", block); }

    static QCheckpointArchive openIfPresent(Path directory, String signature, int count) throws IOException {
        Path path = directory.resolve(NAME);
        if (!Files.exists(path, LinkOption.NOFOLLOW_LINKS)) return null;
        return new QCheckpointArchive(path, signature, count, validate(path, signature, count, null, null));
    }

    boolean contains(int block) { return hashes.containsKey(block) && Files.isRegularFile(path); }

    InputStream openPart(int block) throws IOException {
        ZipFile zip = new ZipFile(path.toFile());
        try {
            ZipEntry entry = zip.getEntry(partName(block));
            if (entry == null) throw new IOException("Packed checkpoint part is missing: " + block);
            return new FilterInputStream(zip.getInputStream(entry)) {
                @Override public void close() throws IOException {
                    try { super.close(); } finally { zip.close(); }
                }
            };
        } catch (Throwable error) { zip.close(); throw error; }
    }

    void copyVerifiedParts(Path directory, OutputStream destination, QAnalysisCheckpoint.PartCopier copier) throws IOException {
        for (int block = 0; block < count; block++) verifyLoosePart(directory, block);
        if (!hashes.equals(validate(path, signature, count, destination, copier)))
            throw new IOException("Packed checkpoint changed while open: " + path);
    }

    void verifyLoosePart(Path directory, int block) throws IOException {
        Path part = directory.resolve(partName(block));
        if (Files.exists(part, LinkOption.NOFOLLOW_LINKS)) {
            requireRegular(part);
            try (InputStream in = Files.newInputStream(part)) {
                if (!hashes.get(block).equals(hash(in, null)))
                    throw new IOException("Loose and packed checkpoint parts disagree: " + block);
            }
        }
    }

    static QCheckpointArchive compact(Path directory, String signature, int count) throws IOException {
        QCheckpointArchive archive = openIfPresent(directory, signature, count);
        if (archive == null) {
            for (int block = 0; block < count; block++) requireRegular(directory.resolve(partName(block)));
            Path temporary = Files.createTempFile(directory, "packed-parts-", ".partial");
            try {
                write(temporary, directory, signature, count);
                try (FileChannel channel = FileChannel.open(temporary, StandardOpenOption.WRITE)) { channel.force(true); }
                Map<Integer, String> hashes = validate(temporary, signature, count, null, null);
                Path published = directory.resolve(NAME);
                // The pooled caller owns the checkpoint lock. Publish before removing any source part.
                try { Files.move(temporary, published, StandardCopyOption.ATOMIC_MOVE); }
                catch (AtomicMoveNotSupportedException e) { Files.move(temporary, published); }
                archive = new QCheckpointArchive(published, signature, count, hashes);
            } finally { Files.deleteIfExists(temporary); }
        }
        // An interrupted prune may leave an archive and some loose parts. Verify every
        // remaining source before deleting any of them; never discard conflicting evidence.
        for (int block = 0; block < count; block++) archive.verifyLoosePart(directory, block);
        for (int block = 0; block < count; block++) Files.deleteIfExists(directory.resolve(partName(block)));
        cleanStaging(directory);
        return archive;
    }

    /** Only disposable copies created by this packer; never per-trait interrupted parts. */
    static void cleanStaging(Path directory) throws IOException {
        try (DirectoryStream<Path> files = Files.newDirectoryStream(directory, "packed-parts-*.partial")) {
            for (Path file : files) { requireRegular(file); Files.delete(file); }
        }
    }

    private static void write(Path target, Path directory, String signature, int count) throws IOException {
        Properties properties = new Properties();
        properties.setProperty("format", FORMAT);
        properties.setProperty("signature", signature);
        properties.setProperty("total_blocks", Integer.toString(count));
        try (ZipOutputStream out = new ZipOutputStream(new BufferedOutputStream(Files.newOutputStream(target), 1 << 20))) {
            // No compression workspace or second whole-result buffer; this is an inode optimization.
            out.setLevel(Deflater.NO_COMPRESSION);
            for (int block = 0; block < count; block++) {
                ZipEntry entry = new ZipEntry(partName(block)); entry.setTime(0); out.putNextEntry(entry);
                try (InputStream in = Files.newInputStream(directory.resolve(partName(block)))) {
                    properties.setProperty("sha256." + block, hash(in, out));
                }
                out.closeEntry();
            }
            ZipEntry metadata = new ZipEntry(METADATA); metadata.setTime(0); out.putNextEntry(metadata);
            properties.store(out, "GPU eQTL packed checkpoint parts"); out.closeEntry();
        }
    }

    private static Map<Integer, String> validate(Path path, String signature, int count, OutputStream copy,
            QAnalysisCheckpoint.PartCopier copier) throws IOException {
        requireRegular(path);
        try (ZipFile zip = new ZipFile(path.toFile())) {
            Set<String> names = new HashSet<>();
            for (Enumeration<? extends ZipEntry> entries = zip.entries(); entries.hasMoreElements();) {
                ZipEntry entry = entries.nextElement();
                if (entry.isDirectory() || !names.add(entry.getName())) throw new IOException("Invalid packed checkpoint entries");
            }
            if (names.size() != (long) count + 1 || !names.contains(METADATA))
                throw new IOException("Packed checkpoint entry count does not match this analysis");
            ZipEntry metadata = zip.getEntry(METADATA);
            if (metadata.getSize() < 0 || metadata.getSize() > 1048576L + 128L * count + 6L * signature.length())
                throw new IOException("Packed checkpoint metadata exceeds its bounded size");
            Properties properties = new Properties();
            CRC32 metadataCrc = new CRC32();
            try (InputStream raw = zip.getInputStream(metadata); CheckedInputStream in = new CheckedInputStream(raw, metadataCrc)) { properties.load(in); }
            if (metadataCrc.getValue() != metadata.getCrc()) throw new IOException("Packed checkpoint metadata checksum mismatch");
            if (!FORMAT.equals(properties.getProperty("format")) || !signature.equals(properties.getProperty("signature"))
                || !Integer.toString(count).equals(properties.getProperty("total_blocks")) || properties.size() != (long) count + 3)
                throw new IOException("Packed checkpoint does not match this analysis");
            Map<Integer, String> hashes = new HashMap<>();
            for (int block = 0; block < count; block++) {
                ZipEntry entry = zip.getEntry(partName(block)); String expected = properties.getProperty("sha256." + block);
                if (entry == null || expected == null || !expected.matches("[0-9a-f]{64}"))
                    throw new IOException("Invalid packed checkpoint part: " + block);
                CRC32 crc = new CRC32(); String actual;
                try (InputStream raw = zip.getInputStream(entry); CheckedInputStream in = new CheckedInputStream(raw, crc)) {
                    if (copier == null) actual = hash(in, copy);
                    else {
                        MessageDigest digest = sha256();
                        copier.copy(block, new DigestInputStream(in, digest), copy);
                        actual = HexFormat.of().formatHex(digest.digest());
                    }
                }
                if (!expected.equals(actual) || crc.getValue() != entry.getCrc())
                    throw new IOException("Packed checkpoint part checksum mismatch: " + block);
                hashes.put(block, expected);
            }
            return hashes;
        }
    }

    private static void requireRegular(Path path) throws IOException {
        if (Files.isSymbolicLink(path) || !Files.isRegularFile(path, LinkOption.NOFOLLOW_LINKS))
            throw new IOException("Expected a regular checkpoint file: " + path);
    }

    private static MessageDigest sha256() {
        try { return MessageDigest.getInstance("SHA-256"); }
        catch (NoSuchAlgorithmException impossible) { throw new IllegalStateException(impossible); }
    }

    private static String hash(InputStream in, OutputStream copy) throws IOException {
        MessageDigest digest = sha256(); byte[] buffer = new byte[65536]; int read;
        while ((read = in.read(buffer)) != -1) { digest.update(buffer, 0, read); if (copy != null) copy.write(buffer, 0, read); }
        return HexFormat.of().formatHex(digest.digest());
    }
}
