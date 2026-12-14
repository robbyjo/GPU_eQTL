/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import gov.nih.eqtl.io.QMatrixRowSource;
import gov.nih.eqtl.io.QRawMatrixCache;
import gov.nih.eqtl.settest.QSetMatrixOperations;
import gov.nih.eqtl.settest.QVariantSetTable;
import gov.nih.gpu.*;
import java.io.IOException;
import java.io.Writer;
import java.nio.channels.FileChannel;
import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;

/** One signed, restartable result/audit pair per trait and MAF ceiling. */
final class QConditionalSkatRunner {
    private QConditionalSkatRunner() {}

    static Path checkpointDirectory(QeQTLAnalysisConfig c) {
        String name=c.getCheckpointDirectory();
        return Path.of(name==null ? c.getOutputFilename()+".conditional-skat-checkpoint" : name)
            .toAbsolutePath().normalize();
    }

    private static QPooledScoreRunner.CisIndex positions(QeQTLAnalysisConfig c) throws IOException {
        return new QPooledScoreRunner.CisIndex(Path.of(c.getTraitPositionsFilename()),new String[0],
            Long.parseLong(c.get("mixed_cis_window")));
    }

    static void validate(QeQTLAnalysisConfig c,QPooledPedigreeModel model,QVariantSetTable sets,
            QMatrixRowSource traits,int[] columns) throws Exception {
        new QConditionalSkatSelection(c,sets);
        var seeds=QConditionalSkatSeeds.load(c,sets);
        Set<String> seedTraits=new HashSet<>();
        var locations=positions(c);
        var requested=QPooledConditionalRunner.readRequested(c.getConditionalTraitsFilename());
        Set<String> found=new HashSet<>();
        try (var reader=traits.open(columns)) {
            QMatrixRowSource.Block row;
            while ((row=reader.readBlock(1))!=null) {
                String trait=row.rowIds()[0];
                if (!seeds.forTrait(trait).isEmpty()) seedTraits.add(trait);
                QPooledConditionalRunner.requireDelimited(trait);
                if (requested!=null && !requested.contains(trait)) continue;
                if (requested!=null) found.add(trait);
                locations.interval(trait);
                try { model.geometry(QPooledScoreRunner.observedMask(row.values()[0],trait)); }
                catch (QPooledPedigreeModel.Unestimable e) { if (!c.getSkipUnestimableTraits()) throw e; }
            }
        }
        seeds.requireTraits(seedTraits);
        QPooledConditionalRunner.requireRequestedFound(requested,found);
        System.out.println("Validated conditional SKAT window coordinates, trait masks and baseline pooled designs.");
    }

    static void run(QeQTLAnalysisConfig c,QPooledPedigreeModel model,QVariantSetTable sets,
            QMatrixRowSource genotypes,int[] columns,QMatrixRowSource traits,int[] traitColumns,
            GpuContext[] contexts,QPooledResultCheckpoint.InputIdentity inputs) throws Exception {
        String stamp=QMixedModelRunner.sourceStamp(c), setStamp=QPooledSkatRunner.definitionStamp(c);
        var selection=new QConditionalSkatSelection(c,sets);
        var seeds=QConditionalSkatSeeds.load(c,sets);
        Set<String> seedTraits=new HashSet<>();
        var locations=positions(c);
        var requested=QPooledConditionalRunner.readRequested(c.getConditionalTraitsFilename());
        Set<String> found=new HashSet<>();
        double[] ceilings=QPooledSkatRunner.cutoffs(c);
        int traitCount=Math.toIntExact(traits.metadata().rowCount());
        int parts=Math.multiplyExact(traitCount,ceilings.length);
        Path output=Path.of(c.getOutputFilename()).toAbsolutePath().normalize();
        Path audit=c.getSetAuditFilename()==null ? Path.of(output+".sets.tsv") : Path.of(c.getSetAuditFilename());
        audit=audit.toAbsolutePath().normalize();
        if (audit.equals(output) || (Files.exists(audit) && Files.exists(output) && Files.isSameFile(audit,output)))
            throw new IllegalArgumentException("Conditional SKAT output and audit must differ");
        Path checkpoint=checkpointDirectory(c);
        Path cache=c.getCacheDirectory()==null ? Path.of(output+".pooled-cache") : Path.of(c.getCacheDirectory());
        Path nulls=c.getMixedNullCacheDirectory()==null ? cache.resolve("pooled-nulls") : Path.of(c.getMixedNullCacheDirectory());
        Path owner=Path.of(checkpoint+".owner.lock");
        Files.createDirectories(owner.getParent());
        try (var channel=FileChannel.open(owner,StandardOpenOption.CREATE,StandardOpenOption.WRITE);
             var lock=QPooledScoreRunner.acquire(channel);
             var pool=new GpuContextPool(contexts);
             var ops=new QSetMatrixOperations(contexts,"cpu".equals(c.get("residualization")));
             var algebra=SpectralLinearAlgebra.open()) {
            String execution="conditional-window-skat-v2;"+c.getSkatConditioning()+";"+sets.signature()+";"
                +model.engine()+";"+ops.executionSignature()+";"+algebra.identity();
            String signature=inputs.signature(c,traitColumns,execution,checkpoint);
            try (var results=QPooledResultCheckpoint.open(checkpoint,signature,parts,c.getResume());
                 var audits=QPooledResultCheckpoint.open(checkpoint.resolve("audit"),"audit;"+signature,parts,
                     c.getResume(),Path.of(checkpoint+".uncommitted/audit"));
                 var raw=genotypes instanceof QRawMatrixCache existing ? existing :
                     QRawMatrixCache.openOrBuild(cache.resolve("aligned-raw"),QRawMatrixCache.signature(genotypes,columns),
                         genotypes,columns,c.getGenotypeBlockRows()>0?c.getGenotypeBlockRows():128,c.getRebuildCache());
                 var reader=traits.open(traitColumns)) {
                int[] rawColumns=genotypes instanceof QRawMatrixCache ? columns : IntStream.range(0,columns.length).toArray();
                String[] sampleIds=genotypes.metadata().sampleIds();
                long selectionNanos=0;
                var initialReads=raw.indexedReadStatistics();
                for (int t=0; t<traitCount; t++) {
                    var row=reader.readBlock(1);
                    if (row==null || row.rowOffset()!=t) throw new IOException("Conditional SKAT trait order changed");
                    String trait=row.rowIds()[0];
                    var fixedWindows=seeds.forTrait(trait);
                    if (!fixedWindows.isEmpty()) seedTraits.add(trait);
                    QPooledConditionalRunner.requireDelimited(trait);
                    boolean included=requested==null || requested.contains(trait);
                    if (included && requested!=null) found.add(trait);
                    var cis=included ? locations.interval(trait) : null;
                    int[] mask=QPooledScoreRunner.observedMask(row.values()[0],trait);
                    String maskHash=QPooledConditionalRunner.maskHash(mask,sampleIds,columns);
                    double[] y=Arrays.stream(mask).mapToDouble(i->row.values()[0][i]).toArray();
                    QPooledPedigreeModel.Fit baseline=null;
                    String reason=included ? null : "trait-not-requested";
                    for (int m=0; m<ceilings.length; m++) {
                        int part=t*ceilings.length+m;
                        boolean resultComplete=results.isComplete(part);
                        if (resultComplete && audits.isComplete(part)) continue;
                        if (baseline==null && reason==null) {
                            try { baseline=QPooledNullCache.fit(model.geometry(mask),y,trait,nulls,c.getRebuildCache()); }
                            catch (QPooledPedigreeModel.Unestimable e) {
                                if (!c.getSkipUnestimableTraits()) throw e;
                                reason="unestimable: "+e.getMessage();
                            }
                        }
                        final var fit=baseline;
                        final String skipped=reason;
                        final double ceiling=ceilings[m];
                        PairWriter calculate=(r,a)->{
                            if (skipped!=null)
                                QConditionalSkatSelection.skipped(a,trait,maskHash,ceiling,mask.length,c.getSkatConditioning(),skipped);
                            else
                                selection.run(trait,maskHash,cis,ceiling,fit,y,raw,rawColumns,ops,algebra,r,a,fixedWindows);
                            requireUnchanged(c,stamp,setStamp);
                        };
                        // Verify a surviving, signed partner before committing its missing counterpart.
                        long started=System.nanoTime();
                        if (resultComplete)
                            audits.writeBlock(part,a->results.writeOrVerifyBlock(part,r->calculate.write(r,a)));
                        else
                            results.writeBlock(part,r->audits.writeOrVerifyBlock(part,a->calculate.write(r,a)));
                        selectionNanos+=System.nanoTime()-started;
                    }
                }
                var reads=raw.indexedReadStatistics();
                System.out.printf(Locale.ROOT,"Conditional SKAT scan and checkpoint seconds=%.3f, indexed rows=%d, read batches=%d%n",
                    selectionNanos/1e9,reads.selectedRows()-initialReads.selectedRows(),
                    reads.selectionCalls()-initialReads.selectionCalls());
                seeds.requireTraits(seedTraits);
                QPooledConditionalRunner.requireRequestedFound(requested,found);
                requireUnchanged(c,stamp,setStamp);
                if (reader.readBlock(1)!=null || !signature.equals(inputs.signature(c,traitColumns,execution,checkpoint)))
                    throw new IOException("Conditional SKAT inputs changed before publication");
                if (c.getVariantSetsFilename()!=null &&
                    !QVariantSetTable.load(Path.of(c.getVariantSetsFilename())).signature().equals(sets.signature()))
                    throw new IOException("Conditional SKAT memberships changed before publication");
                audits.assemble(audit,QConditionalSkatSelection.AUDIT);
                results.assemble(output,QConditionalSkatSelection.HEADER);
                if (c.getKeepCheckpoints()) { audits.compactCompleted(); results.compactCompleted(); }
                else { audits.removeCompleted(); results.removeCompleted(); }
            }
        }
    }

    private static void requireUnchanged(QeQTLAnalysisConfig c,String stamp,String setStamp) throws IOException {
        QMixedModelRunner.requireUnchanged(c,stamp);
        if (!setStamp.equals(QPooledSkatRunner.definitionStamp(c))) throw new IOException("SKAT set definitions changed");
    }

    @FunctionalInterface
    private interface PairWriter { void write(Writer result,Writer audit) throws Exception; }
}
