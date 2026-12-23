/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import java.io.*;
import java.nio.channels.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import gov.nih.eqtl.io.*;
import gov.nih.gpu.*;

/** Opt-in, model-preserving forward/backward conditional selection. No dense SNP LD matrix. */
final class QPooledConditionalRunner {
    private static final String ALGORITHM="pooled-conditional-cis-v2-projection-guard";
    enum BackwardPass { EVERY_STEP, FINAL }
    private static boolean fixedCovariance(QeQTLAnalysisConfig config){return config.getConditionalCovariance().equals("fixed-null");}
    private static String algorithm(QeQTLAnalysisConfig config){return (config.getConditionalTrans()?"pooled-conditional-trans-v2-fixed-cis-projection-guard":ALGORITHM)+(config.getConditionalBackward().equals("final")?";backward-final-v1":"")+(config.getConditionalCycleRestarts()>0?";verified-cycle-restarts-v1:"+config.getConditionalCycleRestarts():"")+(config.getConditionalCycleSearchStates()>0?";verified-cycle-state-search-v3:"+config.getConditionalCycleSearchStates():"")+(fixedCovariance(config)?";fixed-null-covariance-v2":"");}
    static final String HEADER="SNP,Probe,N,DF,Effect,SE,Statistic,log10P,Test,Status,SelectionOrder,ForwardLog10P,ConditioningVariants,VarianceComponents,REMLLogLik,Iterations,MaxProjectedScore,Rank,JointEffect,JointSE,JointWaldLog10P,SampleMaskSHA256";
    static final String AUDIT="Trait\tN\tRank\tCohortN\tEligibleCisVariants\tSignals\tStatus\tRemainingMinLog10P\tNullFitsRequested\tScans\tSelectionTrace\tSampleMaskSHA256";
    private static final String COVARIANCE_COLUMNS="CovariancePolicy,CovarianceFitRank,CovarianceFitREMLLogLik,CovarianceFitMaxProjectedScore,CovarianceFitIterations,CovarianceFitReused,CovarianceFitsRequested,CovarianceFitsExecuted";
    private static String covarianceAudit(QPooledPedigreeModel.Fit fit){return fit==null?"fixed-null\tNA\tNaN\tNaN\t0\tNA\t0\t0":"fixed-null\t"+fit.geometry.p+"\t"+fit.logLik+"\t"+fit.maximumScore+"\t"+fit.iterations+"\t"+fit.reused+"\t1\t"+(fit.reused?0:1);}
    @FunctionalInterface
    private interface ResultRows { void write(Writer writer,String covarianceCsv)throws Exception; }

    private static String recoverCovarianceAudit(QPooledResultCheckpoint audits,int trait,String prefix,String current)throws IOException {
        if(audits.matchesCommittedText(trait,prefix+current+"\n"))return current;
        // A restarted worker may reuse the immutable null first fitted by the interrupted worker.
        // Accept its original provenance only if the entire signed audit row agrees.
        String executed="\tfalse\t1\t1",reused="\ttrue\t1\t0";
        if(current.endsWith(reused)||current.endsWith(executed)) {
            boolean wasReused=current.endsWith(reused);
            String other=current.substring(0,current.length()-(wasReused?reused:executed).length())+(wasReused?executed:reused);
            if(audits.matchesCommittedText(trait,prefix+other+"\n"))return other;
        }
        throw new IOException("Recomputed fixed-null selection differs from its committed audit for trait "+trait);
    }
    static String cisAuditHeader(String dosageSuffix) {
        return dosageSuffix.isEmpty() ? AUDIT : AUDIT+"\tGenotypeQC";
    }
    static String cisAuditHeader(String dosageSuffix,boolean fixed){return covarianceAuditHeader(cisAuditHeader(dosageSuffix),fixed);}
    static String resultHeader(boolean fixed){return HEADER+(fixed?","+COVARIANCE_COLUMNS:"");}
    private static String covarianceAuditHeader(String header,boolean fixed){return fixed?header.replace("NullFitsRequested","GLSFitsRequested")+"\t"+COVARIANCE_COLUMNS.replace(',','\t'):header;}
    private static final String TRANS_AUDIT=AUDIT.replace("EligibleCisVariants","EligibleTransVariants")
        +"\tCisConditioning\tCisHits\tCisAddedRank\tFixedCisVariants";
    interface Locus {
        int size();
        default int blockRows(){return 256;}
        default QConditionalRowWorkers workers(){return QConditionalRowWorkers.SERIAL;}
        String id(int row);
        double[] raw(int row)throws Exception;
        default double[][] raw(int[] indices)throws Exception {
            double[][] values=new double[indices.length][];
            for (int j=0;j<indices.length;j++) values[j]=raw(indices[j]);
            return values;
        }
        double[][] rotated(int first,int count)throws Exception;
    }
    record Hit(int row,QPooledPedigreeModel.Association association,QPooledPedigreeModel.Fit fit) { }
    record Selection(List<Integer> selected,List<Hit> finalTests,Map<Integer,Double> forward,
        Map<Integer,Integer> order,String status,double remainingLog10P,int fits,int scans,String trace,
        QPooledPedigreeModel.Fit jointFit) { }

    static void run(QeQTLAnalysisConfig config,QPooledPedigreeModel model,QMatrixRowSource genotypes,
        int[] genotypeColumns,QMatrixRowSource traits,int[] traitColumns,GpuContext[] contexts,QPooledResultCheckpoint.InputIdentity inputs)throws Exception {
        String stamp=QMixedModelRunner.sourceStamp(config);
        String execution=algorithm(config)+";"+model.engine()+";"+QMixedModelRunner.execution(contexts);
        String dosageSuffix=inputs.dosageSuffix();
        boolean trans=config.getConditionalTrans();
        boolean fixedCovariance=fixedCovariance(config);
        boolean taggedCis=!trans && !dosageSuffix.isEmpty();
        if (taggedCis) execution+=";cis-audit-genotype-qc-v1";
        Path out=Path.of(config.getOutputFilename()).toAbsolutePath().normalize();
        Path checkpoint=QAnalysisPaths.checkpointDirectory(config);
        Path ownerPath=checkpoint.resolveSibling(checkpoint.getFileName()+".owner.lock");
        String signature=inputs.signature(config,traitColumns,execution,checkpoint);
        Files.createDirectories(ownerPath.getParent());
        Set<String> requested=readRequested(config.getConditionalTraitsFilename()),found=new HashSet<>();
        QConditionalCisResults prior=QConditionalCisResults.load(config,dosageSuffix);
        String cisMode=prior!=null?"unique-results":config.getCisConditioning();
        int count=Math.toIntExact(traits.metadata().rowCount()),block=config.getGenotypeBlockRows()>0?config.getGenotypeBlockRows():256;
        Path cache=config.getCacheDirectory()==null?Path.of(out+".conditional-cache"):Path.of(config.getCacheDirectory());
        Path nulls=config.getMixedNullCacheDirectory()==null?cache.resolve("pooled-nulls"):Path.of(config.getMixedNullCacheDirectory());
        try(FileChannel owner=FileChannel.open(ownerPath,StandardOpenOption.CREATE,StandardOpenOption.WRITE);FileLock lock=acquire(owner);
            QPooledResultCheckpoint results=QPooledResultCheckpoint.open(checkpoint,signature,count,config.getResume());
            QPooledResultCheckpoint audits=QPooledResultCheckpoint.open(checkpoint.resolve("audit"),"conditional-audit-v1;"+signature,count,config.getResume(),checkpoint.resolveSibling(checkpoint.getFileName()+".uncommitted").resolve("audit"));
            QRawMatrixCache raw=genotypes instanceof QRawMatrixCache existing ? existing :
                QRawMatrixCache.openOrBuild(cache.resolve("aligned-raw"),QRawMatrixCache.signature(genotypes,genotypeColumns),genotypes,genotypeColumns,block,config.getRebuildCache());
            GpuContextPool pool=new GpuContextPool(contexts);
            QConditionalRowWorkers workers=QConditionalRowWorkers.open(config.getNumThreads(),contexts);
            var reader=traits.open(traitColumns)) {
            System.out.println("Conditional genotype tile row-worker limit: "+workers.workersFor(block));
            QPooledScoreRunner.compile(pool);
            String[] ids=raw.indexedRowIds();for(String id:ids)requireDelimited(id);
            var cis=new QPooledScoreRunner.CisIndex(Path.of(config.getTraitPositionsFilename()),ids,Long.parseLong(config.get("mixed_cis_window")));
            for(int t=0;t<count;t++) {
                var row=reader.readBlock(1);if(row==null||row.rowOffset()!=t||row.rowCount()!=1)throw new IOException("Conditional trait source changed");
                String trait=row.rowIds()[0];requireDelimited(trait);
                if(requested!=null&&requested.contains(trait))found.add(trait);
                boolean resultComplete=results.isComplete(t),auditComplete=audits.isComplete(t);
                if(resultComplete&&auditComplete)continue;
                if(fixedCovariance&&resultComplete)throw new IOException("Committed fixed-null result is missing its prerequisite audit for trait "+trait);
                ResultRows rowsToWrite=(w,covariance)->{};
                QMixedModelRunner.requireUnchanged(config,stamp);
                String report;
                String covarianceAudit=covarianceAudit(null);
                String fixedAudit=cisMode+"\tNA\tNA\t";
                if(requested!=null&&!requested.contains(trait)) {
                    report=trait+"\t0\t0\tNA\t0\t0\tnot-requested\tNaN\t0\t0\t\tNA\n";
                } else {
                    double[] complete=row.values()[0];int[] mask=observedMask(complete);
                    double[] y=Arrays.stream(mask).mapToDouble(i->complete[i]).toArray();
                    int[] cisRows=cis.rows(trait);int[] rows=trans?outsideCis(ids.length,cisRows):cisRows;String maskHash=maskHash(mask,genotypes.metadata().sampleIds(),genotypeColumns);
                    try {
                        var geometry=fixedCovariance?model.fixedNullGeometry(mask):model.geometry(mask);
                        // Estimate the original covariate-only covariance before ANY cis conditioning.
                        QPooledPedigreeModel.Fit covarianceFit=null;
                        if(fixedCovariance) {
                            int previousExecutions=model.fitExecutions();
                            try {
                                covarianceFit=QPooledNullCache.fit(geometry,y,trait,nulls,config.getRebuildCache());
                                covarianceAudit=covarianceAudit(covarianceFit);
                            } catch(QPooledPedigreeModel.Unestimable error) {
                                covarianceAudit="fixed-null\tNA\tNaN\tNaN\t0\tNA\t1\t"+(model.fitExecutions()-previousExecutions);
                                throw error;
                            }
                        }
                        List<String> fixed=new ArrayList<>();
                        if (trans) {
                            Locus local=new CachedLocus(raw,cisRows,ids,mask,geometry,config.getPredictorMissingPolicy(),block,
                                prior==null?config.getConditionalCacheBytes():0,workers);
                            int[] hits=cisHits(config,prior,trait,maskHash,cisRows,ids,geometry,y,local,pool,nulls,covarianceFit);
                            for (int hit:hits) fixed.add(local.id(hit));
                            fixedAudit=cisMode+"\t"+hits.length+"\tNA\t"+String.join(";",fixed);
                            int originalRank=geometry.p;
                            geometry=fixCis(geometry,local,hits,cisMode.equals("all"),fixedCovariance);
                            fixedAudit=cisMode+"\t"+hits.length+"\t"+(geometry.p-originalRank)+"\t"+String.join(";",fixed);
                        }
                        int sampleCount=geometry.n;
                        CachedLocus locus=new CachedLocus(raw,rows,ids,mask,geometry,config.getPredictorMissingPolicy(),block,config.getConditionalCacheBytes(),workers);
                        Selection selection=select(config,trait,geometry,y,locus,pool,nulls,covarianceFit);
                        double[][] joint=jointEffects(geometry,y,locus,selection);
                        if(config.getProfile())System.out.println("Conditional "+(trans?"trans":"cis")+" rotation cache: retained_rows="+locus.cached.length
                            +" locus_rows="+locus.size()+" block_rows="+block+" limit_bytes="+locus.payloadBudget+" full_tile_hits="+locus.fullTileHits);
                        rowsToWrite=(w,covariance)->{
                            for(int k=0;k<selection.finalTests.size();k++) {
                                Hit hit=selection.finalTests.get(k);var a=hit.association;var fit=hit.fit;
                                StringJoiner conditioning=new StringJoiner(";");fixed.forEach(conditioning::add);for(int index:selection.selected)if(index!=hit.row)conditioning.add(locus.id(index));
                                String test="conditional-"+(trans?"trans-":"")+(fixedCovariance?"fixed-null-":"")+"pedigree-block-score";
                                w.write(csv(locus.id(hit.row))+","+csv(trait)+","+sampleCount+",1,"+a.beta()+","+a.se()+","+a.statistic()+","+a.log10P()+","+test+","+selection.status+","+selection.order.get(hit.row)+","+selection.forward.get(hit.row)+","+csv(conditioning.toString())+","+csv(fit.variances())+","+fit.logLik+","+(fixedCovariance?0:fit.iterations)+","+(fixedCovariance?Double.NaN:fit.maximumScore)+","+fit.geometry.p+","+joint[k][0]+","+joint[k][1]+","+joint[k][2]+","+maskHash+covariance+"\n");
                            }
                        };
                        report=trait+"\t"+geometry.n+"\t"+geometry.p+"\t"+model.cohortCounts(mask)+"\t"+rows.length+"\t"+selection.selected.size()+"\t"+selection.status+"\t"+selection.remainingLog10P+"\t"+selection.fits+"\t"+selection.scans+"\t"+selection.trace+"\t"+maskHash+"\n";
                    }catch(QPooledPedigreeModel.Unestimable error) {
                        if(!config.getSkipUnestimableTraits())throw error;
                        report=trait+"\t"+mask.length+"\tNA\t"+model.cohortCounts(mask)+"\t"+rows.length+"\t0\tunestimable:"+clean(error.getMessage())+"\tNaN\t0\t0\t\t"+maskHash+"\n";
                    }
                }
                String extra=trans?"\t"+fixedAudit:taggedCis?"\t"+dosageSuffix.substring(1):"";
                String auditPrefix=report.substring(0,report.length()-1)+extra+(fixedCovariance?"\t":"");
                if(fixedCovariance&&auditComplete)covarianceAudit=recoverCovarianceAudit(audits,t,auditPrefix,covarianceAudit);
                final String audit=auditPrefix+(fixedCovariance?covarianceAudit:"")+"\n";
                final String covarianceCsv=fixedCovariance?","+covarianceAudit.replace('\t',','):"";
                final ResultRows resultRows=rowsToWrite;
                // The audit owns fixed-null execution provenance, including for zero-signal traits.
                if(fixedCovariance&&!auditComplete)audits.writeBlock(t,w->w.write(audit));
                if(!resultComplete)results.writeBlock(t,w->resultRows.write(w,covarianceCsv));
                if(!fixedCovariance&&!auditComplete)audits.writeBlock(t,w->w.write(audit));
                QMixedModelRunner.requireUnchanged(config,stamp);
                System.out.println("Conditional "+(trans?"trans ":"cis ")+trait+": "+audit.strip());
            }
            if(reader.readBlock(1)!=null)throw new IOException("Conditional trait source grew");
            requireRequestedFound(requested,found);
            if(!signature.equals(inputs.signature(config,traitColumns,execution,checkpoint)))throw new IOException("Conditional inputs changed");
            audits.assemble(Path.of(out+".conditional.tsv"),covarianceAuditHeader(trans?TRANS_AUDIT:cisAuditHeader(dosageSuffix),fixedCovariance));results.assemble(out,resultHeader(fixedCovariance));
            if(config.getKeepCheckpoints()){audits.compactCompleted();results.compactCompleted();}
            else {audits.removeCompleted();results.removeCompleted();}
        }
    }
    private static int[] cisHits(QeQTLAnalysisConfig config,QConditionalCisResults prior,String trait,
            String maskHash,int[] cisRows,String[] ids,QPooledPedigreeModel.Geometry geometry,double[] y,
            Locus local,GpuContextPool pool,Path nulls,QPooledPedigreeModel.Fit covarianceFit)throws Exception {
        if (prior!=null) return prior.resolve(trait,maskHash,cisRows,ids);
        if (config.getCisConditioning().equals("all")) {
            var fit=covarianceFit!=null?covarianceFit:QPooledNullCache.fit(geometry,y,trait,nulls,config.getRebuildCache());
            return marginalHits(local,fit,pool,Math.log10(config.getCisHitP()));
        }
        Selection selected=select(config,trait,geometry,y,local,pool,nulls,covarianceFit);
        if (!selected.status.equals("complete"))
            throw new IOException("Conditional cis selection for "+trait+" is "+selected.status);
        return selected.selected.stream().mapToInt(Integer::intValue).toArray();
    }
    private static QPooledPedigreeModel.Geometry fixCis(QPooledPedigreeModel.Geometry geometry,Locus local,
            int[] hits,boolean allowAliases,boolean fixedCovariance)throws Exception {
        // Restrict transient workspace when many marginal hits share a small genotype column space.
        int batch=Math.min(128,local.blockRows());
        for (int first=0;first<hits.length;first+=batch) {
            int[] tile=Arrays.copyOfRange(hits,first,Math.min(hits.length,first+batch));
            double[][] added=local.raw(tile);
            geometry=fixedCovariance?geometry.conditionedOnCisFixedCovariance(added,allowAliases):geometry.conditionedOnCis(added,allowAliases);
        }
        return geometry;
    }
    static int[] outsideCis(int total,int[] cis) {
        int[] trans=new int[total-cis.length];
        int c=0,t=0;
        for (int i=0;i<total;i++) {
            if (c<cis.length && cis[c]==i) c++;
            else trans[t++]=i;
        }
        return trans;
    }
    private static Selection select(QeQTLAnalysisConfig config,String trait,QPooledPedigreeModel.Geometry base,
            double[] y,Locus locus,GpuContextPool pool,Path nulls,QPooledPedigreeModel.Fit covarianceFit)throws Exception {
        BackwardPass backward=config.getConditionalBackward().equals("final")?BackwardPass.FINAL:BackwardPass.EVERY_STEP;
        return select(trait,base,y,locus,Math.log10(config.getConditionalP()),config.getConditionalMaxSignals(),
            pool,nulls,config.getRebuildCache(),backward,config.getConditionalCycleRestarts(),config.getConditionalCycleSearchStates(),covarianceFit);
    }
    private static java.util.function.IntFunction<QPooledPedigreeModel.Association> scoreRows(Locus locus,
            double[][] genotypes, double[][] products, QPooledPedigreeModel.Fit fit,
            java.util.function.IntPredicate eligible) {
        java.util.function.IntFunction<QPooledPedigreeModel.Association> score =
                row -> eligible.test(row) ? fit.score(genotypes[row], products[row]) : null;
        if (locus.workers() == QConditionalRowWorkers.SERIAL) return score;
        var scores = new QPooledPedigreeModel.Association[genotypes.length];
        locus.workers().forEach(scores.length, row -> scores[row] = score.apply(row));
        return row -> scores[row];
    }
    private static int[] marginalHits(Locus locus,QPooledPedigreeModel.Fit fit,GpuContextPool pool,double cutoff)throws Exception {
        var hits=java.util.stream.IntStream.builder();
        var tiles = new QPooledScoreRunner.ProductTiles(fit,pool,locus.workers());
        for (int first=0;first<locus.size();first+=locus.blockRows()) {
            double[][] g=locus.rotated(first,Math.min(locus.blockRows(),locus.size()-first));
            double[][] products=tiles.products(g);
            var scores=scoreRows(locus,g,products,fit,j -> true);
            for (int j=0;j<g.length;j++) {
                var a=scores.apply(j);
                if (a.status().equals("ok") && a.log10P()<=cutoff) hits.add(first+j);
            }
        }
        return hits.build().toArray();
    }
    static Selection select(String trait,QPooledPedigreeModel.Geometry base,double[] y,Locus locus,double cutoff,int maximum,GpuContextPool pool,Path nulls)throws Exception {
        return select(trait,base,y,locus,cutoff,maximum,pool,nulls,false);
    }
    static Selection select(String trait,QPooledPedigreeModel.Geometry base,double[] y,Locus locus,double cutoff,int maximum,GpuContextPool pool,Path nulls,boolean rebuild)throws Exception {
        return select(trait,base,y,locus,cutoff,maximum,pool,nulls,rebuild,BackwardPass.EVERY_STEP);
    }
    static Selection select(String trait,QPooledPedigreeModel.Geometry base,double[] y,Locus locus,double cutoff,int maximum,GpuContextPool pool,Path nulls,boolean rebuild,BackwardPass backward)throws Exception {
        return select(trait,base,y,locus,cutoff,maximum,pool,nulls,rebuild,backward,0);
    }
    static Selection select(String trait,QPooledPedigreeModel.Geometry base,double[] y,Locus locus,double cutoff,int maximum,GpuContextPool pool,Path nulls,boolean rebuild,BackwardPass backward,int restarts)throws Exception {
        return select(trait,base,y,locus,cutoff,maximum,pool,nulls,rebuild,backward,restarts,0,null);
    }
    static Selection select(String trait,QPooledPedigreeModel.Geometry base,double[] y,Locus locus,double cutoff,int maximum,GpuContextPool pool,Path nulls,boolean rebuild,BackwardPass backward,int restarts,QPooledPedigreeModel.Fit covarianceFit)throws Exception {
        return select(trait,base,y,locus,cutoff,maximum,pool,nulls,rebuild,backward,restarts,0,covarianceFit);
    }
    static Selection select(String trait,QPooledPedigreeModel.Geometry base,double[] y,Locus locus,double cutoff,int maximum,GpuContextPool pool,Path nulls,boolean rebuild,BackwardPass backward,int restarts,int states)throws Exception {
        return select(trait,base,y,locus,cutoff,maximum,pool,nulls,rebuild,backward,restarts,states,null);
    }
    static Selection select(String trait,QPooledPedigreeModel.Geometry base,double[] y,Locus locus,double cutoff,int maximum,GpuContextPool pool,Path nulls,boolean rebuild,BackwardPass backward,int restarts,int states,QPooledPedigreeModel.Fit covarianceFit)throws Exception {
        if(restarts<0||restarts>64)throw new IllegalArgumentException("conditional-cycle-restarts must be 0..64");
        if(states<0||states>1024)throw new IllegalArgumentException("conditional-cycle-search-states must be 0..1024");
        var zero=covarianceFit==null?null:base.fitFixedCovariance(covarianceFit);
        Set<Integer> attempted=new LinkedHashSet<>();
        Selection primary=selectOnce(trait,base,y,locus,cutoff,maximum,pool,nulls,rebuild,backward,Set.of(),attempted,false,covarianceFit,zero);
        if(!primary.status.equals("selection-cycle"))return primary;
        Set<Integer> candidates=new LinkedHashSet<>(primary.selected);candidates.addAll(attempted);
        Selection recovered=recoverCycle(primary,new ArrayList<>(candidates),restarts,cutoff,
            excluded->selectOnce(trait,base,y,locus,cutoff,maximum,pool,nulls,rebuild,backward,Set.of(excluded),new LinkedHashSet<>(),true,covarianceFit,zero),
            candidate->{
                var full=candidate.jointFit;int extraFits=0;
                if(full==null){full=zero!=null?zero:nulls==null?base.fit(y):QPooledNullCache.fit(base,y,trait,nulls,rebuild);extraFits=1;}
                Hit next=scan(locus,candidate.selected,full,pool);
                return new StoppingScan(next==null,next==null?0:next.association.log10P(),extraFits);
            });
        if(states==0||!recovered.status.equals("selection-cycle"))return recovered;
        return searchCycleSelections(trait,base,y,locus,pool,nulls,rebuild,maximum,cutoff,recovered,states,covarianceFit);
    }
    static Selection searchCycleSelections(String trait,QPooledPedigreeModel.Geometry base,double[] y,Locus locus,GpuContextPool pool,Path nulls,boolean rebuild,int maximum,double cutoff,Selection primary,int states)throws Exception {
        return searchCycleSelections(trait,base,y,locus,pool,nulls,rebuild,maximum,cutoff,primary,states,null);
    }
    static Selection searchCycleSelections(String trait,QPooledPedigreeModel.Geometry base,double[] y,Locus locus,GpuContextPool pool,Path nulls,boolean rebuild,int maximum,double cutoff,Selection primary,int states,QPooledPedigreeModel.Fit covarianceFit)throws Exception {
        Map<String,QPooledPedigreeModel.Fit> fits=covarianceFit==null?new LinkedHashMap<>(16,.75f,true):new FixedFitCache(covarianceFit,base.fitFixedCovariance(covarianceFit));
        Set<List<Integer>> scanned=new HashSet<>();
        return searchCycleStates(primary,states,maximum,cutoff,request->
            expandCycleState(trait,base,y,locus,pool,nulls,rebuild,maximum,cutoff,fits,scanned,request));
    }
    record StateExpansion(Selection proposal,List<Selection> children,boolean exhausted) {
        StateExpansion(Selection proposal,List<Selection> children){this(proposal,children,false);}
    }
    interface StateEvaluator { StateExpansion evaluate(Selection request)throws Exception; }
    /** Explore alternative additions at the cycling set; every acceptance still scans the full locus. */
    static Selection searchCycleStates(Selection primary,int budget,int maximum,double cutoff,StateEvaluator evaluate)throws Exception {
        if(budget<0||budget>1024)throw new IllegalArgumentException("conditional-cycle-search-states must be 0..1024");
        if(budget==0||!primary.status.equals("selection-cycle"))return primary;
        Deque<Selection> queue=new ArrayDeque<>();queue.add(primary);
        List<Integer> union=stateKey(new ArrayList<>(primary.forward.keySet()));
        if(union.size()>primary.selected.size()&&union.size()<=maximum)
            queue.addLast(new Selection(union,List.of(),primary.forward,primary.order,"selection-cycle",Double.NaN,0,0,"phase:cycle-state-union-seed;rows:"+union.toString().replace(" ",""),null));
        Set<List<Integer>> visited=new HashSet<>(),expanded=new HashSet<>();
        StringJoiner trace=new StringJoiner(";");trace.add(primary.trace);
        int count=0,fits=primary.fits,scans=primary.scans;
        while(!queue.isEmpty()&&count<budget) {
            Selection request=queue.removeFirst();List<Integer> key=stateKey(request.selected);
            if(!visited.add(key))continue;
            trace.add("phase:cycle-state:"+(++count)+":rows:"+key.toString().replace(" ",""));
            StateExpansion next;
            try {next=evaluate.evaluate(request);}
            catch(UnestimableRestart failure){fits+=failure.fits;scans+=failure.scans;trace.add(failure.trace);trace.add("phase:cycle-state-fit-failed:"+(failure.getCause() instanceof ArithmeticException?"REML-nonconvergence":"unestimable"));continue;}
            Selection proposal=next.proposal;fits+=proposal.fits;scans+=proposal.scans;trace.add(proposal.trace);
            Set<Integer> selected=new HashSet<>(proposal.selected),tested=new HashSet<>();
            boolean valid=selected.size()==proposal.selected.size()&&selected.size()<=maximum&&proposal.finalTests.size()==selected.size();
            for(Hit hit:proposal.finalTests)valid&=tested.add(hit.row)&&selected.contains(hit.row)&&hit.association.status().equals("ok")&&Double.isFinite(hit.association.log10P())&&hit.association.log10P()<=cutoff;
            if(valid&&tested.equals(selected)&&proposal.status.equals("complete")&&Double.isFinite(proposal.remainingLog10P)&&(next.exhausted||proposal.remainingLog10P>cutoff)) {
                trace.add("phase:cycle-state-full-locus-verified");
                return new Selection(proposal.selected,proposal.finalTests,proposal.forward,proposal.order,"complete",proposal.remainingLog10P,fits,scans,trace.toString(),proposal.jointFit);
            }
            if(!expanded.add(stateKey(proposal.selected)))continue;
            for(Selection child:next.children)if(child.selected.size()<=maximum&&!visited.contains(stateKey(child.selected)))queue.addLast(child);
        }
        trace.add("phase:cycle-state-budget-exhausted");
        return new Selection(primary.selected,primary.finalTests,primary.forward,primary.order,primary.status,primary.remainingLog10P,fits,scans,trace.toString(),primary.jointFit);
    }
    private static List<Integer> stateKey(List<Integer> selected){return selected.stream().sorted().toList();}
    private static StateExpansion expandCycleState(String trait,QPooledPedigreeModel.Geometry base,double[] y,Locus locus,GpuContextPool pool,Path nulls,boolean rebuild,int maximum,double cutoff,Map<String,QPooledPedigreeModel.Fit> fits,Set<List<Integer>> scanned,Selection request)throws Exception {
        List<Integer> selected=new ArrayList<>(stateKey(request.selected));int[] requested={0};int scans=0;
        StringJoiner trace=new StringJoiner(";");
        if(request.trace.startsWith("phase:cycle-state-admit;")||request.trace.startsWith("phase:cycle-state-union-seed;"))trace.add(request.trace);
        trace.add("phase:cycle-state-backward");
        try {
            prune(trait,base,y,locus,selected,cutoff,fits,nulls,requested,rebuild,trace);
            List<Integer> state=stateKey(selected);
            if(scanned.contains(state)) {
                // Retain only small state keys, not all prior model/geometry arrays.
                // A complete state would already have returned; this is never an acceptance.
                trace.add("phase:cycle-state-already-scanned");
                return new StateExpansion(new Selection(state,List.of(),request.forward,request.order,"selection-cycle",Double.NaN,requested[0],0,trace.toString(),null),List.of());
            }
            List<Hit> tests=new ArrayList<>();
            for(int index:selected) {
                List<Integer> other=new ArrayList<>(selected);other.remove(Integer.valueOf(index));
                var reduced=fit(trait,base,y,locus,other,fits,nulls,requested,rebuild);double[] g=locus.rotated(index,1)[0];
                tests.add(new Hit(index,reduced.score(g,reduced.products(g)),reduced));
            }
            var joint=fit(trait,base,y,locus,selected,fits,nulls,requested,rebuild);
            // Bound the proposal pool; every original variant still participates in the stopping scan.
            Comparator<Hit> best=Comparator.comparingDouble((Hit h)->h.association.log10P()).thenComparing(h->locus.id(h.row));
            Comparator<Branch> ranked=(a,b)->best.compare(a.hit,b.hit);
            PriorityQueue<Branch> alternatives=new PriorityQueue<>(513,ranked.reversed());double remaining=0;boolean exhausted=true;
            var tiles = new QPooledScoreRunner.ProductTiles(joint,pool,locus.workers());
            for(int first=0;first<locus.size();first+=locus.blockRows()) {
                double[][] g=locus.rotated(first,Math.min(locus.blockRows(),locus.size()-first));double[][] products=tiles.products(g);
                int offset=first;
                var scores=scoreRows(locus,g,products,joint,j -> !selected.contains(offset+j));
                for(int j=0;j<g.length;j++) {
                    int index=first+j;var a=scores.apply(j);if(a==null)continue;
                    if(!a.status().equals("ok"))continue;
                    if(!Double.isFinite(a.log10P()))throw new ArithmeticException("Nonfinite conditional state-search association");
                    exhausted=false;
                    remaining=Math.min(remaining,a.log10P());
                    if(a.log10P()<=cutoff){alternatives.add(new Branch(new Hit(index,a,joint),g[j]));if(alternatives.size()>512)alternatives.remove();}
                }
            }
            scans++;
            boolean complete=exhausted||remaining>cutoff;String status=complete?"complete":selected.size()>=maximum?"limit-reached":"selection-cycle";
            Selection proposal=new Selection(List.copyOf(selected),List.copyOf(tests),request.forward,request.order,status,remaining,requested[0],scans,trace.toString(),joint);
            List<Selection> children=new ArrayList<>();
            List<double[]> directions=new ArrayList<>();
            if(!complete&&selected.size()<maximum) {
              BranchProjector projector=branchProjector(joint);
              for(Branch branch:alternatives.stream().sorted(ranked).toList()) {
                double[] direction=branchDirection(projector,branch.rotated);if(direction==null)continue;
                boolean alias=false;
                for(double[] previous:directions){double dot=0;for(int i=0;i<direction.length;i++)dot+=direction[i]*previous[i];if(dot*dot>=1-1e-12){alias=true;break;}}
                if(alias)continue;
                directions.add(direction);Hit hit=branch.hit;
                List<Integer> added=new ArrayList<>(selected);added.add(hit.row);added.sort(Integer::compareTo);
                Map<Integer,Double> forward=new HashMap<>(request.forward);forward.put(hit.row,hit.association.log10P());
                Map<Integer,Integer> order=new HashMap<>(request.order);order.put(hit.row,order.values().stream().mapToInt(Integer::intValue).max().orElse(0)+1);
                children.add(new Selection(List.copyOf(added),List.of(),Map.copyOf(forward),Map.copyOf(order),"selection-cycle",Double.NaN,0,0,"phase:cycle-state-admit;add:"+locus.id(hit.row)+":"+hit.association.log10P(),null));
                if(children.size()==16)break;
              }
            }
            StateExpansion result=new StateExpansion(proposal,List.copyOf(children),exhausted);scanned.add(state);return result;
        }catch(QPooledPedigreeModel.Unestimable error){throw new UnestimableRestart(requested[0],scans,trace.toString(),error);}
        catch(ArithmeticException error){
            if(!String.valueOf(error.getMessage()).startsWith("Pooled REML did not converge:"))throw error;
            throw new UnestimableRestart(requested[0],scans,trace.toString(),error);
        }
    }
    private record Branch(Hit hit,double[] rotated) { }
    private record BranchProjector(double[] roots,double[] basis,int n,int p) { }
    private static BranchProjector branchProjector(QPooledPedigreeModel.Fit fit) {
        int n=fit.geometry.n,p=fit.geometry.p;double[] roots=new double[n],design=new double[Math.multiplyExact(n,p)];
        for(int i=0;i<n;i++){roots[i]=Math.sqrt(fit.weights[i]);for(int a=0;a<p;a++)design[i*p+a]=roots[i]*fit.geometry.q[i][a];}
        try(var algebra=SpectralLinearAlgebra.open()) {
            return new BranchProjector(roots,algebra.projectResidual(design,new double[n],n,p).orthonormalColumns(),n,p);
        }
    }
    /** Direction comparison is proposal deduplication, never a filter in the full-locus test. */
    private static double[] branchDirection(BranchProjector projection,double[] rotated) {
        int n=projection.n,p=projection.p;double[] residual=new double[n],coefficients=new double[p];
        for(int i=0;i<n;i++){residual[i]=rotated[i]*projection.roots[i];for(int a=0;a<p;a++)coefficients[a]+=projection.basis[i*p+a]*residual[i];}
        for(int i=0;i<n;i++)for(int a=0;a<p;a++)residual[i]-=projection.basis[i*p+a]*coefficients[a];
        Arrays.fill(coefficients,0);
        for(int i=0;i<n;i++)for(int a=0;a<p;a++)coefficients[a]+=projection.basis[i*p+a]*residual[i];
        double norm=0;for(int i=0;i<n;i++){for(int a=0;a<p;a++)residual[i]-=projection.basis[i*p+a]*coefficients[a];norm+=residual[i]*residual[i];}
        if(!(norm>0)||!Double.isFinite(norm))return null;
        double length=Math.sqrt(norm);for(int i=0;i<n;i++)residual[i]/=length;return residual;
    }
    interface CycleRestart { Selection search(int temporarilyExcluded)throws Exception; }
    interface FullStoppingScan { StoppingScan scan(Selection selection)throws Exception; }
    record StoppingScan(boolean exhausted,double log10P,int extraFits) { }
    static final class UnestimableRestart extends Exception {
        final int fits,scans;final String trace;
        UnestimableRestart(int fits,int scans,String trace,Throwable cause){super(cause);this.fits=fits;this.scans=scans;this.trace=trace;}
    }
    /** A restricted proposal is never a result until the original full locus passes its stopping scan. */
    static Selection recoverCycle(Selection primary,List<Integer> candidates,int maximum,double cutoff,CycleRestart restart,FullStoppingScan verify)throws Exception {
        if(maximum<0||maximum>64)throw new IllegalArgumentException("conditional-cycle-restarts must be 0..64");
        if(maximum==0||!primary.status.equals("selection-cycle"))return primary;
        StringJoiner trace=new StringJoiner(";");trace.add(primary.trace);int fits=primary.fits,scans=primary.scans,attempt=0;
        for(int excluded:new LinkedHashSet<>(candidates)) {
            if(attempt>=maximum)break;
            trace.add("phase:cycle-restart:"+(++attempt)+":exclude-row:"+excluded);
            Selection proposal;
            try {proposal=restart.search(excluded);}
            catch(UnestimableRestart failure){fits+=failure.fits;scans+=failure.scans;trace.add(failure.trace);trace.add("phase:cycle-restart-unestimable");continue;}
            fits+=proposal.fits;scans+=proposal.scans;trace.add(proposal.trace);
            if(!proposal.status.equals("complete")||proposal.selected.contains(excluded)||proposal.selected.size()!=proposal.finalTests.size())continue;
            Set<Integer> selected=new HashSet<>(proposal.selected),tested=new HashSet<>();
            boolean valid=selected.size()==proposal.selected.size();
            for(Hit hit:proposal.finalTests)valid&=tested.add(hit.row)&&selected.contains(hit.row)&&hit.association.status().equals("ok")&&Double.isFinite(hit.association.log10P())&&hit.association.log10P()<=cutoff;
            if(!valid||!tested.equals(selected))continue;
            StoppingScan stop=verify.scan(proposal);scans++;fits+=stop.extraFits;
            if(stop.extraFits<0)throw new IllegalArgumentException("Negative fit count");
            if(Double.isFinite(stop.log10P)&&(stop.exhausted||stop.log10P>cutoff)) {
                trace.add("phase:cycle-full-locus-verified");
                return new Selection(proposal.selected,proposal.finalTests,proposal.forward,proposal.order,"complete",stop.log10P,fits,scans,trace.toString(),proposal.jointFit);
            }
            trace.add("phase:cycle-full-locus-rejected");
        }
        trace.add("phase:cycle-recovery-exhausted");
        return new Selection(primary.selected,primary.finalTests,primary.forward,primary.order,primary.status,primary.remainingLog10P,fits,scans,trace.toString(),primary.jointFit);
    }
    private static final class FixedFitCache extends LinkedHashMap<String,QPooledPedigreeModel.Fit> {
        final QPooledPedigreeModel.Fit covarianceFit,zero;
        FixedFitCache(QPooledPedigreeModel.Fit covarianceFit,QPooledPedigreeModel.Fit zero){super(16,.75f,true);this.covarianceFit=covarianceFit;this.zero=zero;}
    }
    private static Selection selectOnce(String trait,QPooledPedigreeModel.Geometry base,double[] y,Locus locus,double cutoff,int maximum,GpuContextPool pool,Path nulls,boolean rebuild,BackwardPass backward,Set<Integer> excluded,Set<Integer> attempted,boolean trial,QPooledPedigreeModel.Fit covarianceFit,QPooledPedigreeModel.Fit zero)throws Exception {
        List<Integer> selected=new ArrayList<>();Map<Integer,Double> forward=new HashMap<>();Map<Integer,Integer> order=new HashMap<>();
        Map<String,QPooledPedigreeModel.Fit> fits=covarianceFit==null?new LinkedHashMap<>(16,.75f,true):new FixedFitCache(covarianceFit,zero);
        Set<String> visited=new HashSet<>();visited.add("[]");StringJoiner trace=new StringJoiner(";");int[] requested={0};int scans=0,sequence=0;
        String status="complete";double remaining=0;
        try {
        while(true) {
            var fit=fit(trait,base,y,locus,selected,fits,nulls,requested,rebuild);
            Hit best=scan(locus,selected,fit,pool,excluded);scans++;remaining=best==null?0:best.association.log10P();
            if(best==null||remaining>cutoff||selected.size()>=maximum) {
                if(backward==BackwardPass.FINAL&&!selected.isEmpty()) {
                    trace.add("phase:backward");int before=selected.size();
                    prune(trait,base,y,locus,selected,cutoff,fits,nulls,requested,rebuild,trace);
                    if(selected.size()!=before) {
                        if(!visited.add(selected.toString())){status="selection-cycle";remaining=Double.NaN;break;}
                        continue; // A changed conditioning set requires a fresh stopping scan.
                    }
                }
                if(best!=null&&remaining<=cutoff)status="limit-reached";
                break;
            }
            int added=best.row;attempted.add(added);selected.add(added);selected.sort(Integer::compareTo);forward.put(added,remaining);order.put(added,++sequence);
            trace.add("add:"+locus.id(added)+":"+remaining);
            if(backward==BackwardPass.EVERY_STEP)prune(trait,base,y,locus,selected,cutoff,fits,nulls,requested,rebuild,trace);
            if(!visited.add(selected.toString())){status="selection-cycle";remaining=Double.NaN;break;}
        }
        List<Hit> finalTests=new ArrayList<>();
        for(int index:selected) {
            List<Integer> other=new ArrayList<>(selected);other.remove(Integer.valueOf(index));
            var reduced=fit(trait,base,y,locus,other,fits,nulls,requested,rebuild);double[] g=locus.rotated(index,1)[0];
            finalTests.add(new Hit(index,reduced.score(g,reduced.products(g)),reduced));
        }
        var joint=selected.isEmpty()?null:fit(trait,base,y,locus,selected,fits,nulls,requested,rebuild);
        return new Selection(List.copyOf(selected),List.copyOf(finalTests),Map.copyOf(forward),Map.copyOf(order),status,remaining,requested[0],scans,trace.toString(),joint);
        } catch(QPooledPedigreeModel.Unestimable error) {
            if(trial)throw new UnestimableRestart(requested[0],scans,trace.toString(),error);
            throw error;
        }
    }
    private static void prune(String trait,QPooledPedigreeModel.Geometry base,double[] y,Locus locus,List<Integer> selected,double cutoff,Map<String,QPooledPedigreeModel.Fit> fits,Path nulls,int[] requested,boolean rebuild,StringJoiner trace)throws Exception {
        while(!selected.isEmpty()) {
            Hit worst=null;
            for(int index:selected) {
                List<Integer> other=new ArrayList<>(selected);other.remove(Integer.valueOf(index));
                var reduced=fit(trait,base,y,locus,other,fits,nulls,requested,rebuild);
                double[] g=locus.rotated(index,1)[0];var a=reduced.score(g,reduced.products(g));
                if(!a.status().equals("ok")||a.log10P()>cutoff) {
                    Hit hit=new Hit(index,a,reduced);
                    if(worst==null||a.log10P()>worst.association.log10P()||(a.log10P()==worst.association.log10P()&&locus.id(index).compareTo(locus.id(worst.row))>0))worst=hit;
                }
            }
            if(worst==null)break;
            selected.remove(Integer.valueOf(worst.row));trace.add("remove:"+locus.id(worst.row)+":"+worst.association.log10P());
        }
    }
    private static QPooledPedigreeModel.Fit fit(String trait,QPooledPedigreeModel.Geometry base,double[] y,Locus locus,List<Integer> selected,Map<String,QPooledPedigreeModel.Fit> fits,Path nulls,int[] requested,boolean rebuild)throws Exception {
        String key=selected.toString();var old=fits.get(key);if(old!=null)return old;
        double[][] conditioning=new double[selected.size()][];for(int j=0;j<conditioning.length;j++)conditioning[j]=locus.raw(selected.get(j));
        FixedFitCache fixed=fits instanceof FixedFitCache cache?cache:null;
        var geometry=selected.isEmpty()?base:fixed!=null?base.conditionedFixedCovariance(conditioning):base.conditioned(conditioning);
        requested[0]++;var fit=fixed!=null?(selected.isEmpty()?fixed.zero:geometry.fitFixedCovariance(fixed.covarianceFit)):nulls==null?geometry.fit(y):QPooledNullCache.fit(geometry,y,trait,nulls,rebuild);
        fits.put(key,fit);if(fits.size()>64)fits.remove(fits.keySet().iterator().next());return fit;
    }
    private static Hit scan(Locus locus,List<Integer> selected,QPooledPedigreeModel.Fit fit,GpuContextPool pool)throws Exception {
        return scan(locus,selected,fit,pool,Set.of());
    }
    private static Hit scan(Locus locus,List<Integer> selected,QPooledPedigreeModel.Fit fit,GpuContextPool pool,Set<Integer> excluded)throws Exception {
        Hit best=null;
        var tiles = new QPooledScoreRunner.ProductTiles(fit,pool,locus.workers());
        for(int first=0;first<locus.size();first+=locus.blockRows()) {
            double[][] g=locus.rotated(first,Math.min(locus.blockRows(),locus.size()-first));double[][] products=tiles.products(g);
            int offset=first;
            var scores=scoreRows(locus,g,products,fit,j -> !selected.contains(offset+j) && !excluded.contains(offset+j));
            for(int j=0;j<g.length;j++) {
                int index=first+j;var a=scores.apply(j);if(a==null||!a.status().equals("ok"))continue;
                if(best==null||a.log10P()<best.association.log10P()||(a.log10P()==best.association.log10P()&&locus.id(index).compareTo(locus.id(best.row))<0))best=new Hit(index,a,fit);
            }
        }
        return best;
    }
    /** Joint GLS in original response units; selected columns follow the reported selected order. */
    static double[][] jointEffects(QPooledPedigreeModel.Geometry base,double[] y,Locus locus,Selection selection)throws Exception {
        int k=selection.selected.size();double[][] result=new double[k][3];if(k==0)return result;
        var fit=selection.jointFit;int n=base.n,p=base.p+k;double[] design=new double[Math.multiplyExact(n,p)],response=y.clone();
        // An offset absorbed by the base design must not erase small genotype effects.
        // Do not translate when an intercept exists only through selected genotypes.
        if(base.hasIntercept)for(int i=0;i<n;i++)response[i]-=y[0];
        response=base.rotate(response);
        double[][] selected=new double[k][];for(int j=0;j<k;j++)selected[j]=locus.rotated(selection.selected.get(j),1)[0];
        for(int i=0;i<n;i++){double w=Math.sqrt(fit.weights[i]);response[i]=(response[i]/fit.responseScale)*w;for(int j=0;j<base.p;j++)design[i*p+j]=w*base.q[i][j];for(int j=0;j<k;j++)design[i*p+base.p+j]=w*selected[j][i];}
        try(var algebra=SpectralLinearAlgebra.open()) {
            var qr=algebra.projectResidual(design,response,n,p);double[] q=qr.orthonormalColumns(),upper=qr.upper(),b=new double[p];
            for(int i=0;i<n;i++)for(int j=0;j<p;j++)b[j]+=q[i*p+j]*response[i];
            for(int j=p-1;j>=0;j--){for(int a=j+1;a<p;a++)b[j]-=upper[j*p+a]*b[a];b[j]/=upper[j*p+j];}
            double[][] inverse=new double[p][p];for(int col=0;col<p;col++)for(int row=p-1;row>=0;row--){double v=row==col?1:0;for(int j=row+1;j<p;j++)v-=upper[row*p+j]*inverse[j][col];inverse[row][col]=v/upper[row*p+row];}
            for(int j=0;j<k;j++){int a=base.p+j;double v=0;for(double c:inverse[a])v+=c*c;double beta=b[a]*fit.responseScale,se=Math.sqrt(v)*fit.responseScale,z=beta/se;result[j]=new double[]{beta,se,jdistlib.ChiSquare.cumulative(z*z,1,false,true)/Math.log(10)};for(double value:result[j])if(!Double.isFinite(value))throw new ArithmeticException("Nonfinite conditional joint estimate");}
        }
        return result;
    }
    static Locus memoryLocus(String[] ids,double[][] raw,QPooledPedigreeModel.Geometry geometry) {
        double[][] centered=new double[raw.length][];for(int i=0;i<raw.length;i++)centered[i]=prepare(raw[i],QMissingValuePolicy.MEAN);
        double[][] rotated=geometry.rotateRows(centered);
        return new Locus(){public int size(){return ids.length;}public String id(int i){return ids[i];}public double[] raw(int i){return centered[i].clone();}public double[][] rotated(int first,int count){return Arrays.copyOfRange(rotated,first,first+count);}};
    }
    static final class CachedLocus implements Locus {
        final QRawMatrixCache source;final int[] rows,mask;final String[] ids;final QPooledPedigreeModel.Geometry geometry;final QMissingValuePolicy policy;
        final double[][] cached;final int block;final QConditionalRowWorkers workers;
        final long payloadBudget;
        private long fullTileHits;
        CachedLocus(QRawMatrixCache source,int[] rows,String[] allIds,int[] mask,QPooledPedigreeModel.Geometry geometry,QMissingValuePolicy policy,int block,long budget,QConditionalRowWorkers workers)throws Exception {
            this.workers=workers;
            this.source=source;this.rows=rows;this.mask=mask;this.geometry=geometry;this.policy=policy;this.block=block;ids=allIds;
            payloadBudget = Math.min(budget, Runtime.getRuntime().maxMemory() / 4);
            long rowBytes = (long) Double.BYTES * mask.length;
            int cacheRows = rowBytes == 0 ? rows.length : (int) Math.min(rows.length, payloadBudget / rowBytes);
            if (cacheRows < rows.length) cacheRows -= cacheRows % block;
            cached = new double[cacheRows][];
            for (int first = 0; first < cacheRows; first += block) {
                double[][] tile = load(first, Math.min(block, cacheRows - first));
                System.arraycopy(tile, 0, cached, first, tile.length);
            }
        }
        public int size(){return rows.length;}public String id(int i){return ids[rows[i]];}
        public int blockRows(){return block;}
        public QConditionalRowWorkers workers(){return workers;}
        public double[] raw(int i)throws Exception{return prepareOwned(source.readRows(new int[]{rows[i]},mask).values()[0],policy);}
        public double[][] raw(int[] indices)throws Exception {
            int[] selected=Arrays.stream(indices).map(j->rows[j]).toArray();
            double[][] values=source.readRows(selected,mask).values();
            for (int j=0;j<values.length;j++) prepareOwned(values[j],policy);
            return values;
        }
        public double[][] rotated(int first, int count) throws Exception {
            // A partial cache must reproduce the uncached call's native BLAS tile shape.
            boolean originalTile = first % block == 0 && count == block;
            if (first + count <= cached.length && (cached.length == rows.length || originalTile)) {
                if (originalTile) fullTileHits++;
                return Arrays.copyOfRange(cached, first, first + count);
            }
            return load(first, count);
        }
        private double[][] load(int first,int count)throws Exception {
            double[][] values=source.readRows(Arrays.copyOfRange(rows,first,first+count),mask).values();
            // readRows returns private arrays. Only publish them to the cache once rotation completes.
            workers.forEach(values.length, j -> prepareOwned(values[j],policy));
            return geometry.rotateOwnedRows(values,workers);
        }
    }
    private static double[] prepare(double[] original,QMissingValuePolicy policy) {
        return prepareOwned(original.clone(),policy);
    }
    private static double[] prepareOwned(double[] g,QMissingValuePolicy policy) {
        double sum=0;int called=0;
        for(double v:g){if(Double.isInfinite(v))throw new IllegalArgumentException("Infinite conditional genotype");if(!QMissingnessScan.isMissing(v)){sum+=v;called++;}}
        if(called<g.length&&policy==QMissingValuePolicy.ERROR)throw new IllegalArgumentException("Missing conditional genotype");
        double fill=policy==QMissingValuePolicy.ZERO||called==0?0:sum/called;
        // On a complete row the first pass already accumulated the identical ordered sum.
        if(called<g.length) {
            sum=0;
            for(int i=0;i<g.length;i++) {
                if(QMissingnessScan.isMissing(g[i]))g[i]=fill;
                sum+=g[i];
            }
        }
        double mean=sum/g.length;
        for(int i=0;i<g.length;i++)g[i]-=mean;
        return g;
    }
    private static int[] observedMask(double[] y){for(double v:y)if(Double.isInfinite(v))throw new IllegalArgumentException("Infinite conditional trait");return java.util.stream.IntStream.range(0,y.length).filter(i->!QMissingnessScan.isMissing(y[i])).toArray();}
    static Set<String> readRequested(String filename)throws IOException {
        if(filename==null)return null;Set<String> ids=new HashSet<>();for(String id:Files.readAllLines(Path.of(filename),StandardCharsets.UTF_8)){requireDelimited(id);if(id.isBlank()||!ids.add(id))throw new IOException("Blank or duplicate requested conditional trait");}if(ids.isEmpty())throw new IOException("Empty requested conditional trait file");return ids;
    }
    static String maskHash(int[] mask,String[] ids,int[] columns)throws Exception {MessageDigest digest=MessageDigest.getInstance("SHA-256");for(int i:mask){digest.update(ids[columns[i]].getBytes(StandardCharsets.UTF_8));digest.update((byte)0);}return HexFormat.of().formatHex(digest.digest());}
    static void requireDelimited(String id){if(id.contains("\t")||id.contains("\r")||id.contains("\n")||id.contains(";"))throw new IllegalArgumentException("Conditional ID contains an output delimiter");}
    static void requireRequestedFound(Set<String> requested,Set<String> found)throws IOException {
        if(requested!=null&&!found.equals(requested)){Set<String> missing=new TreeSet<>(requested);missing.removeAll(found);throw new IOException("Requested conditional trait IDs absent: "+missing.size());}
    }
    private static String clean(String value){return value.replace('\t',' ').replace('\r',' ').replace('\n',' ');}
    private static String csv(String value){return "\""+value.replace("\"","\"\"")+"\"";}
    private static FileLock acquire(FileChannel channel)throws IOException {try{FileLock lock=channel.tryLock();if(lock==null)throw new IOException("Conditional checkpoint already owned");return lock;}catch(OverlappingFileLockException error){throw new IOException("Conditional checkpoint already owned",error);}}
}
