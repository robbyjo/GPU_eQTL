/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class QCheckpointArchiveTest {
    @Test void completedPartsStayByteIdenticalAndResumeFromTwoFiles(@TempDir Path root) throws Exception {
        Path dir=root.resolve("cp");var cp=QAnalysisCheckpoint.open(dir,"signed-model",3,false,true);
        cp.writeBlock(0,w->w.write("alpha,1\n"));cp.writeBlock(1,w->{});cp.writeBlock(2,w->w.write("β,-0.0\n"));
        cp.assemble(root.resolve("before.csv"),"header");byte[] expected=Files.readAllBytes(root.resolve("before.csv"));byte[] manifest=Files.readAllBytes(dir.resolve("manifest.properties"));
        cp.compactCompleted();assertTrue(cp.isPacked());assertEquals(3,cp.completedCount());
        try(var files=Files.list(dir)){assertEquals(2,files.count());}
        assertArrayEquals(manifest,Files.readAllBytes(dir.resolve("manifest.properties")));
        var resumed=QAnalysisCheckpoint.open(dir,"signed-model",3,true,true);resumed.assemble(root.resolve("after.csv"),"header");
        assertArrayEquals(expected,Files.readAllBytes(root.resolve("after.csv")));
        assertThrows(IOException.class,()->QAnalysisCheckpoint.open(dir,"other-model",3,true,true));
        assertThrows(IOException.class,()->resumed.writeBlock(0,w->w.write("overwrite")));
    }
    @Test void incompleteCheckpointsAreNeverPacked(@TempDir Path root) throws Exception {
        var cp=QAnalysisCheckpoint.open(root.resolve("cp"),"sig",2,false,true);cp.writeBlock(0,w->w.write("committed"));
        assertThrows(IOException.class,cp::compactCompleted);assertTrue(Files.exists(cp.directory().resolve("block-00000000.part")));assertFalse(Files.exists(cp.directory().resolve("parts.zip")));
    }
    @Test void interruptedPruneResumesWithoutRewritingArchive(@TempDir Path root) throws Exception {
        Path dir=root.resolve("cp");var cp=QAnalysisCheckpoint.open(dir,"sig",2,false,true);cp.writeBlock(0,w->w.write("one"));cp.writeBlock(1,w->w.write("two"));cp.compactCompleted();
        byte[] archive=Files.readAllBytes(dir.resolve("parts.zip"));Files.writeString(dir.resolve("block-00000000.part"),"one");
        var resumed=QAnalysisCheckpoint.open(dir,"sig",2,true,true);
        resumed.assemble(root.resolve("matching.csv"),"header");
        assertEquals("header"+System.lineSeparator()+"onetwo",Files.readString(root.resolve("matching.csv")));
        resumed.compactCompleted();
        assertFalse(Files.exists(dir.resolve("block-00000000.part")));assertArrayEquals(archive,Files.readAllBytes(dir.resolve("parts.zip")));
        resumed.removeCompleted();assertFalse(Files.exists(dir));
    }
    @Test void conflictingLoosePartIsPreserved(@TempDir Path root) throws Exception {
        Path dir=root.resolve("cp");var cp=QAnalysisCheckpoint.open(dir,"sig",1,false,true);cp.writeBlock(0,w->w.write("good"));cp.compactCompleted();
        Files.writeString(dir.resolve("block-00000000.part"),"conflict");assertThrows(IOException.class,cp::compactCompleted);
        assertEquals("conflict",Files.readString(dir.resolve("block-00000000.part")));assertTrue(Files.exists(dir.resolve("parts.zip")));
    }
    @Test void assemblyRejectsConflictingLooseCopyWithoutReplacingPublishedOutput(@TempDir Path root) throws Exception {
        Path dir=root.resolve("cp"),output=root.resolve("published.csv");
        var cp=QAnalysisCheckpoint.open(dir,"sig",2,false,true);
        cp.writeBlock(0,w->w.write("one\n"));cp.writeBlock(1,w->w.write("two\n"));cp.compactCompleted();
        byte[] archive=Files.readAllBytes(dir.resolve("parts.zip"));
        Files.writeString(output,"previous published output\n");
        byte[] published=Files.readAllBytes(output);
        Files.writeString(dir.resolve("block-00000001.part"),"conflicting evidence\n");
        assertThrows(IOException.class,()->cp.assemble(output,"header"));
        assertArrayEquals(published,Files.readAllBytes(output));
        assertEquals("conflicting evidence\n",Files.readString(dir.resolve("block-00000001.part")));
        assertArrayEquals(archive,Files.readAllBytes(dir.resolve("parts.zip")));
    }
    @Test void corruptedArchiveFailsBeforeAnyLooseFileIsDeleted(@TempDir Path root) throws Exception {
        Path dir=root.resolve("cp");var cp=QAnalysisCheckpoint.open(dir,"sig",1,false,true);cp.writeBlock(0,w->w.write("good"));cp.compactCompleted();
        rewrite(dir.resolve("parts.zip"),"block-00000000.part","corrupt".getBytes(java.nio.charset.StandardCharsets.UTF_8));
        assertThrows(IOException.class,()->QAnalysisCheckpoint.open(dir,"sig",1,true,true));
        assertThrows(IOException.class,()->cp.assemble(root.resolve("bad.csv"),"header"));assertFalse(Files.exists(root.resolve("bad.csv")));
    }
    @Test void packedStorageCannotBeSubstitutedFromAnotherModel(@TempDir Path root) throws Exception {
        var a=QAnalysisCheckpoint.open(root.resolve("a"),"a-model",1,false,true);a.writeBlock(0,w->w.write("same bytes"));a.compactCompleted();
        var b=QAnalysisCheckpoint.open(root.resolve("b"),"b-model",1,false,true);b.writeBlock(0,w->w.write("same bytes"));b.compactCompleted();
        Files.copy(root.resolve("a/parts.zip"),root.resolve("b/parts.zip"),StandardCopyOption.REPLACE_EXISTING);
        assertThrows(IOException.class,()->QAnalysisCheckpoint.open(root.resolve("b"),"b-model",1,true,true));
    }
    @Test void uncommittedEvidenceIsNotRemovedByPacking(@TempDir Path root) throws Exception {
        var cp=QAnalysisCheckpoint.open(root.resolve("cp"),"sig",1,false,true);cp.writeBlock(0,w->w.write("good"));
        Path evidence=cp.directory().resolve("block-00000000.partial");Files.writeString(evidence,"interrupted");
        Path staging=cp.directory().resolve("packed-parts-interrupted.partial");Files.writeString(staging,"unfinished archive copy");
        cp.compactCompleted();assertEquals("interrupted",Files.readString(evidence));assertFalse(Files.exists(staging));
    }
    static void rewrite(Path archive,String entryName,byte[] replacement) throws Exception {
        Map<String,byte[]> entries=new LinkedHashMap<>();
        try(ZipFile zip=new ZipFile(archive.toFile())){for(var e=zip.entries();e.hasMoreElements();){var entry=e.nextElement();try(var in=zip.getInputStream(entry)){entries.put(entry.getName(),in.readAllBytes());}}}
        entries.put(entryName,replacement);Path temp=archive.resolveSibling("replacement.zip");
        try(ZipOutputStream out=new ZipOutputStream(Files.newOutputStream(temp))){for(var e:entries.entrySet()){out.putNextEntry(new ZipEntry(e.getKey()));out.write(e.getValue());out.closeEntry();}}
        Files.move(temp,archive,StandardCopyOption.REPLACE_EXISTING);
    }
}
