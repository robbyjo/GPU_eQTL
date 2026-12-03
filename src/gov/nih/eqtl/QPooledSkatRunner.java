/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import gov.nih.eqtl.io.*;
import gov.nih.eqtl.settest.*;
import gov.nih.eqtl.settest.QVariantSetTable.SetDefinition;
import gov.nih.gpu.*;
import java.io.*;
import java.nio.channels.FileChannel;
import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;
import static java.nio.file.StandardOpenOption.*;

final class QPooledSkatRunner {
    private static final String HEADER = "Set_ID,Trait_ID,MAF_upper_exclusive,Variants,N,Statistic,P_value,log10P,P_value_method";
    private static final String AUDIT = "Set_ID\tTrait_ID\tMAF_upper_exclusive\tN\tRequested\tAbsent\tIncluded\tPatterns\tStatus\tIncluded_variant_IDs\tCohort_N\tVariance_components\tREML_logLik\tMax_projected_score";
    static double[] cutoffs(QeQTLAnalysisConfig config) {
        String value = config.get("pooled_skat_maf_cutoffs");
        if (value == null) throw new IllegalArgumentException("Specify --pooled-skat-maf-cutoffs (such as 0.002,0.01)");
        double[] values = Arrays.stream(value.split(",",-1)).mapToDouble(Double::parseDouble).toArray();
        double previous=0;
        for (double v : values) {
            if (!(v>previous && v<=0.5)) throw new IllegalArgumentException("Pooled SKAT MAF ceilings must increase in (0,0.5]");
            previous=v;
        }
        return values;
    }

    static void run(QeQTLAnalysisConfig config,QPooledPedigreeModel model,QVariantSetTable definitions,
            QMatrixRowSource genotypes,int[] columns,QMatrixRowSource traits,int[] traitColumns,GpuContext[] contexts,
            QPooledResultCheckpoint.InputIdentity inputs) throws Exception {
        double[] ceilings = cutoffs(config);
        boolean direct = "direct".equals(config.get("pooled_skat_schedule"));
        int size = config.getSetBlockSize()==0 ? 2 : config.getSetBlockSize();
        int blocks = Math.toIntExact((definitions.sets().size()+(long)size-1)/size);
        int traitCount = Math.toIntExact(traits.metadata().rowCount());
        int total = Math.multiplyExact(blocks,traitCount);
        QSetTestPolicy policy = new QSetTestPolicy(config.getSetMinimumMaf(),config.getSetMaximumMaf(),
            config.getSetMinimumMac(),config.getSetMaximumMac(),config.getPredictorMissingPolicy(),
            QSetTestPolicy.FailurePolicy.parse(config.getSetAbsentVariantPolicy(),QSetTestPolicy.FailurePolicy.ERROR),
            QSetTestPolicy.FailurePolicy.parse(config.getSetDegeneratePolicy(),QSetTestPolicy.FailurePolicy.ERROR));
        Path out = Path.of(config.getOutputFilename()).toAbsolutePath().normalize();
        Path audit = config.getSetAuditFilename()==null ? Path.of(out+".sets.tsv") : Path.of(config.getSetAuditFilename()).toAbsolutePath().normalize();
        if (out.equals(audit)) throw new IllegalArgumentException("Pooled SKAT output and audit must differ");
        Path cp = config.getCheckpointDirectory()==null ? Path.of(out+".pooled-skat-checkpoint") : Path.of(config.getCheckpointDirectory()).toAbsolutePath().normalize();
        Path cache = config.getCacheDirectory()==null ? Path.of(out+".pooled-cache") : Path.of(config.getCacheDirectory());
        Path nulls = config.getMixedNullCacheDirectory()==null ? cache.resolve("pooled-nulls") : Path.of(config.getMixedNullCacheDirectory());
        Files.createDirectories(cp.getParent());
        String stamp=QMixedModelRunner.sourceStamp(config);
        String defStamp = definitionStamp(config);
        long kernelNanos=0;
        try (var channel=FileChannel.open(Path.of(cp+".owner.lock"),CREATE,WRITE);
             var lock=QPooledScoreRunner.acquire(channel);
             var owner=new GpuContextPool(contexts);
             var ops=new QSetMatrixOperations(contexts,"cpu".equals(config.get("residualization")));
             var algebra=SpectralLinearAlgebra.open()) {
            String identity="pooled-skat-v2-original-units;"+definitions.signature()+";"+model.engine()+";"+ops.executionSignature()+";"+algebra.identity();
            String signature=inputs.signature(config,traitColumns,identity,cp);
            try (var results=QPooledResultCheckpoint.open(cp,signature,total,config.getResume());
                 var audits=QPooledResultCheckpoint.open(cp.resolve("audit"),"audit;"+signature,total,config.getResume(),Path.of(cp+".uncommitted/audit"));
                 var raw=genotypes instanceof QRawMatrixCache existing ? existing :
                     QRawMatrixCache.openOrBuild(cache.resolve("aligned-raw"),QRawMatrixCache.signature(genotypes,columns),
                     genotypes,columns,Math.max(1,config.getGenotypeBlockRows()==0?128:config.getGenotypeBlockRows()),config.getRebuildCache());
                 var reader=traits.open(traitColumns)) {
                int[] all=genotypes instanceof QRawMatrixCache ? columns : IntStream.range(0,columns.length).toArray();
                for (int t=0; t<traitCount; t++) {
                    var row=reader.readBlock(1);
                    if(row==null || row.rowOffset()!=t) throw new IOException("Pooled SKAT trait order changed");
                    String trait=row.rowIds()[0];
                    if (trait.matches("(?s).*[\t\r\n].*")) throw new IOException("Invalid trait ID in TSV");
                    int[] mask=QPooledScoreRunner.observedMask(row.values()[0],trait);
                    String cohort=model.cohortCounts(mask);
                    QPooledPedigreeModel.Fit fit=null;
                    boolean attempted=false;
                    for (int b=0; b<blocks; b++) {
                        int part=t*blocks+b;
                        if (results.isComplete(part)&&audits.isComplete(part)) continue;
                        if (!attempted) {
                            attempted=true;
                            double[] y=Arrays.stream(mask).mapToDouble(i->row.values()[0][i]).toArray();
                            try { fit=QPooledNullCache.fit(model.geometry(mask),y,trait,nulls,config.getRebuildCache()); }
                            catch (QPooledPedigreeModel.Unestimable e) { if (!config.getSkipUnestimableTraits()) throw e; }
                        }
                        var sets=definitions.sets().subList(b*size,(int)Math.min((b+1L)*size,definitions.sets().size()));
                        StringBuilder output=new StringBuilder(), diagnostics=new StringBuilder();
                        long start=System.nanoTime();
                        scan(sets,raw,all,fit,policy,ceilings,direct,ops,algebra,trait,mask.length,cohort,
                            config.getThresholdType().equals("pval")?config.getThresholdValue():1,output,diagnostics);
                        kernelNanos+=System.nanoTime()-start;
                        QMixedModelRunner.requireUnchanged(config,stamp);
                        if (!definitionStamp(config).equals(defStamp)) throw new IOException("Set definitions changed during scan");
                        if (!results.isComplete(part)) results.writeBlock(part,w->w.write(output.toString()));
                        if (!audits.isComplete(part)) audits.writeBlock(part,w->w.write(diagnostics.toString()));
                    }
                    if (fit!=null) System.out.println("Pooled SKAT null source="+(fit.reused?"cache":"computed"));
                }
                if (reader.readBlock(1)!=null || !signature.equals(inputs.signature(config,traitColumns,identity,cp))
                        || !definitionStamp(config).equals(defStamp)) throw new IOException("Pooled SKAT inputs changed");
                audits.assemble(audit,AUDIT);results.assemble(out,HEADER);
                if (config.getKeepCheckpoints()) { audits.compactCompleted();results.compactCompleted(); }
                else { audits.removeCompleted();results.removeCompleted(); }
            }
        }
        System.out.println("Pooled SKAT window processing seconds="+kernelNanos/1e9);
    }

    private static String definitionStamp(QeQTLAnalysisConfig c) throws IOException {
        if (c.getVariantSetsFilename()==null) return "";
        var a=Files.readAttributes(Path.of(c.getVariantSetsFilename()),java.nio.file.attribute.BasicFileAttributes.class);
        return a.fileKey()+":"+a.size()+":"+a.lastModifiedTime();
    }

    private static void scan(List<SetDefinition> sets,QRawMatrixCache raw,int[] all,QPooledPedigreeModel.Fit fit,
            QSetTestPolicy policy,double[] ceilings,boolean direct,QSetMatrixOperations ops,SpectralLinearAlgebra algebra,
            String trait,int n,String cohort,double threshold,StringBuilder output,StringBuilder audit) throws Exception {
        Set<String> wanted=new LinkedHashSet<>();
        for (var set:sets) for (var e:set.entries()) wanted.add(e.variantId());
        var block=fit==null ? null : raw.readSelected(wanted,all);
        var shared=fit==null||direct ? null : new QPooledSkatTile(sets,block,fit,policy,ceilings[ceilings.length-1],true,ops);
        for (var set:sets) for (double ceiling:ceilings) {
            QPooledSkatTile.Test test=null;
            if (fit!=null) {
                var tile=direct ? new QPooledSkatTile(List.of(set),block,fit,policy,ceiling,false,ops) : shared;
                test=tile.test(set,ceiling,algebra);
                if (test.result()==null && policy.degenerateSet()==QSetTestPolicy.FailurePolicy.ERROR)
                    throw new IllegalArgumentException("Degenerate pooled SKAT set "+set.id()+" at "+ceiling);
            }
            var r=test==null ? null : test.result();
            if (r!=null && r.p()<=threshold) output.append(csv(set.id())).append(',').append(csv(trait)).append(',')
                .append(ceiling).append(',').append(test.included().size()).append(',').append(n).append(',')
                .append(r.statistic()/fit.responseScale/fit.responseScale).append(',').append(r.p()).append(',').append(Math.log10(r.p())).append(',').append(csv(r.method())).append('\n');
            String status=fit==null ? "skipped-unestimable-mask" : r==null ? "skipped-degenerate" : "analyzed";
            audit.append(set.id()).append('\t').append(trait).append('\t').append(ceiling).append('\t').append(n).append('\t')
                .append(set.entries().size()).append('\t').append(test==null?"NA":test.absent()).append('\t')
                .append(test==null?"NA":test.included().size()).append('\t').append(test==null?"NA":test.patterns()).append('\t')
                .append(status).append('\t').append(test==null?"":String.join(";",test.included())).append('\t')
                .append(cohort).append('\t').append(fit==null?"NA":fit.variances()).append('\t').append(fit==null?"NA":fit.logLik)
                .append('\t').append(fit==null?"NA":fit.maximumScore).append('\n');
        }
    }
    private static String csv(String value) { return "\""+value.replace("\"","\"\"")+"\""; }
}
