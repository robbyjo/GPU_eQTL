/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;
import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class QPooledResultCheckpointTest {
    @Test void assemblyRejectsLateDigestFailureWithoutReplacingOutput(@TempDir Path root) throws Exception {
        for (boolean packed : new boolean[]{false,true}) {
            Path dir=root.resolve("check-"+packed), output=root.resolve("existing.csv");
            Files.writeString(output,"previous result");
            try (var cp=QPooledResultCheckpoint.open(dir,"signed",3,false)) {
                cp.writeBlock(0,w->w.write("α".repeat(80000)));
                cp.writeBlock(1,w->{});
                cp.writeBlock(2,w->w.write("last"));
                if (packed) cp.compactCompleted();
            }
            Path index=dir.resolve("trait-digests.bin");
            byte[] records=Files.readAllBytes(index);
            for (boolean missing : new boolean[]{false,true}) {
                if (missing) java.util.Arrays.fill(records,records.length-32,records.length,(byte)0);
                else records[records.length-1]^=1;
                Files.write(index,records);
                try (var cp=QPooledResultCheckpoint.open(dir,"signed",3,true)) {
                    assertThrows(java.io.IOException.class,()->cp.assemble(output,"header"));
                }
                assertEquals("previous result",Files.readString(output));
                assertArrayEquals(records,Files.readAllBytes(index));
                try (var files=Files.list(root)) {
                    assertFalse(files.anyMatch(p->p.getFileName().toString().endsWith(".partial")));
                }
            }
        }
    }

    @Test void packed256TraitCheckpointRetainsDigestsAndByteIdenticalAssembly(@TempDir Path root)throws Exception {
        Path dir=root.resolve("packed");int[] ids=java.util.stream.IntStream.range(0,256).toArray();byte[] expected,index;
        try(var cp=QPooledResultCheckpoint.open(dir,"signature",256,false)){
            cp.writeBlocks(ids,w->{for(int i:ids)w[i].write(i+",value\n");});cp.assemble(root.resolve("before.csv"),"id,value");
            expected=Files.readAllBytes(root.resolve("before.csv"));index=Files.readAllBytes(dir.resolve("trait-digests.bin"));cp.compactCompleted();
            try(var files=Files.list(dir)){assertEquals(3,files.count());}
            assertArrayEquals(index,Files.readAllBytes(dir.resolve("trait-digests.bin")));
        }
        try(var cp=QPooledResultCheckpoint.open(dir,"signature",256,true)){
            for(int i:ids)assertTrue(cp.isComplete(i));cp.assemble(root.resolve("after.csv"),"id,value");assertArrayEquals(expected,Files.readAllBytes(root.resolve("after.csv")));
            cp.removeCompleted();assertFalse(Files.exists(dir));
        }
    }
    @Test void maximumBatchRecoveryFits128MiBHeap(@TempDir Path root)throws Exception {
        Path log=root.resolve("bounded-heap.log");
        var child=new ProcessBuilder(Path.of(System.getProperty("java.home"),"bin","java").toString(),
            "-Xmx128m","-cp",System.getProperty("java.class.path"),HeapChild.class.getName(),root.toString())
            .redirectErrorStream(true).redirectOutput(log.toFile()).start();
        try {
            assertTrue(child.waitFor(60,java.util.concurrent.TimeUnit.SECONDS),"Bounded-heap recovery timed out");
            assertEquals(0,child.exitValue(),Files.readString(log));
        } finally {if(child.isAlive()){child.destroyForcibly();child.waitFor();}}
    }
    public static final class HeapChild {
        public static void main(String[] args)throws Exception {
            var test=new QPooledResultCheckpointTest();
            test.maximumBatchCommitsIterativelyAndPreservesFailedParts(Path.of(args[0]));
            test.packed256TraitCheckpointRetainsDigestsAndByteIdenticalAssembly(Path.of(args[0]).resolve("packed-case"));
        }
    }
    @Test void maximumBatchCommitsIterativelyAndPreservesFailedParts(@TempDir Path root)throws Exception {
        Path dir=root.resolve("batch");int[] ids=java.util.stream.IntStream.range(0,256).toArray();
        try(var parts=QPooledResultCheckpoint.open(dir,"batch-signature",256,false)) {
            assertThrows(java.io.IOException.class,()->parts.writeBlocks(ids,w->{w[0].write("interrupted\n");w[255].write("last interrupted\n");throw new java.io.IOException("synthetic interruption");}));
            for(int i:ids)assertFalse(parts.isComplete(i));
            parts.writeBlocks(ids,w->{for(int i:ids)w[i].write(i+",value\n");});
            for(int i:ids)assertTrue(parts.isComplete(i));
            parts.assemble(root.resolve("first.csv"),"id,value");
            byte[] before=Files.readAllBytes(root.resolve("first.csv"));
            parts.writeBlocks(ids,w->{for(var writer:w)writer.write("must not replace committed parts\n");});
            parts.assemble(root.resolve("resumed.csv"),"id,value");assertArrayEquals(before,Files.readAllBytes(root.resolve("resumed.csv")));
            assertThrows(IllegalArgumentException.class,()->parts.writeBlocks(new int[]{0,0},w->{}));
        }
        try(var retained=Files.list(root.resolve("batch.uncommitted"))){assertEquals(256,retained.count());}
    }
    @Test void partsResumeWithDigestAndRejectMutation(@TempDir Path root)throws Exception {
        Path dir=root.resolve("checkpoint");
        try(var parts=QPooledResultCheckpoint.open(dir,"signature",2,false)) {
            parts.writeBlock(0,w->w.write("a,1\n"));assertTrue(parts.isComplete(0));assertFalse(parts.isComplete(1));
        }
        try(var parts=QPooledResultCheckpoint.open(dir,"signature",2,true)) {
            assertTrue(parts.isComplete(0));parts.writeBlock(1,w->w.write("b,2\n"));
            parts.assemble(root.resolve("out.csv"),"ID,Value");assertEquals(3,Files.readAllLines(root.resolve("out.csv")).size());
            Files.writeString(dir.resolve("block-00000000.part"),"tampered\n");assertThrows(java.io.IOException.class,()->parts.isComplete(0));
        }
    }
    @Test void incompletePartsAreRetainedAndPairedCleanupIsSafe(@TempDir Path root)throws Exception {
        Path dir=root.resolve("checkpoint");
        try(var parts=QPooledResultCheckpoint.open(dir,"signature",1,false)) {
            Files.writeString(dir.resolve("block-00000000.part"),"uncommitted\n");assertFalse(parts.isComplete(0));
            parts.writeBlock(0,w->w.write("valid\n"));
            try(var retained=Files.list(root.resolve("checkpoint.uncommitted"))){assertEquals(1,retained.count());}
            parts.assemble(root.resolve("out.csv"),"header");parts.removeCompleted();assertFalse(Files.exists(dir));
        }
    }
    @Test void missingCommittedPartAndTruncatedDigestIndexFail(@TempDir Path root)throws Exception {
        Path dir=root.resolve("checkpoint");
        try(var parts=QPooledResultCheckpoint.open(dir,"signature",1,false)) {
            parts.writeBlock(0,w->w.write("valid\n"));Files.delete(dir.resolve("block-00000000.part"));
            assertThrows(java.io.IOException.class,()->parts.isComplete(0));
        }
        Files.write(dir.resolve("trait-digests.bin"),new byte[]{1,2});assertThrows(java.io.IOException.class,()->QPooledResultCheckpoint.open(dir,"signature",1,true));
    }
    @Test void missingDigestIndexCannotEraseCommitKnowledge(@TempDir Path root)throws Exception {
        Path dir=root.resolve("checkpoint");
        try(var parts=QPooledResultCheckpoint.open(dir,"signature",1,false)){parts.writeBlock(0,w->w.write("committed\n"));}
        Files.delete(dir.resolve("trait-digests.bin"));
        assertThrows(java.io.IOException.class,()->{try(var ignored=QPooledResultCheckpoint.open(dir,"signature",1,true)){};});
        assertEquals("committed\n",Files.readString(dir.resolve("block-00000000.part")));
        assertFalse(Files.exists(dir.resolve("trait-digests.bin")));
    }
    @Test void nestedAuditRecoveryRetainsEvidenceOutsideCleanedCheckpoint(@TempDir Path root)throws Exception {
        Path dir=root.resolve("checkpoint");
        try(var results=QPooledResultCheckpoint.open(dir,"result-signature",1,false);
            var audits=QPooledResultCheckpoint.open(dir.resolve("audit"),"audit-signature",1,false,root.resolve("checkpoint.uncommitted/audit"))) {
            Files.writeString(dir.resolve("audit/block-00000000.partial"),"interrupted audit\n");
            results.writeBlock(0,w->w.write("valid result\n"));audits.writeBlock(0,w->w.write("valid audit\n"));
            audits.assemble(root.resolve("audit.tsv"),"header");results.assemble(root.resolve("result.csv"),"header");
            audits.removeCompleted();results.removeCompleted();
        }
        assertFalse(Files.exists(dir));
        try(var files=Files.walk(root.resolve("checkpoint.uncommitted"))){assertTrue(files.filter(Files::isRegularFile).anyMatch(p->{try{return Files.readString(p).equals("interrupted audit\n");}catch(Exception e){throw new RuntimeException(e);}}));}
    }
}
