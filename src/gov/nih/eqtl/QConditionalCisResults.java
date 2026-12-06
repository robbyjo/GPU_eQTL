/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import com.csvreader.CsvReader;
import gov.nih.eqtl.io.QDelimitedMatrixSource;
import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** A completed per-trait conditional cis selection, including traits with no surviving SNPs. */
final class QConditionalCisResults {
    private record Trait(String status,int eligible,int signals,String mask,String[] covariance,Set<String> ids) {}
    private final Map<String,Trait> traits=new HashMap<>();

    static QConditionalCisResults load(QeQTLAnalysisConfig config,String dosageSuffix) throws IOException {
        String filename=config.getConditionalCisResultsFilename();
        if (filename==null) return null;
        Path csv=Path.of(filename), audit=Path.of(config.getConditionalCisAuditFilename());
        Path out=Path.of(config.getOutputFilename());
        for (Path input:List.of(csv,audit)) {
            for (Path target:List.of(out,Path.of(out+".conditional.tsv"))) {
                if (Files.exists(target) && Files.isSameFile(input,target))
                    throw new IOException("Conditional trans output would overwrite cis input: "+input);
            }
        }
        QConditionalCisResults result=new QConditionalCisResults();
        boolean fixed=config.getConditionalCovariance().equals("fixed-null");
        try (BufferedReader reader=Files.newBufferedReader(audit)) {
            boolean tagged=!dosageSuffix.isEmpty();
            if (!QPooledConditionalRunner.cisAuditHeader(dosageSuffix,fixed).equals(reader.readLine()))
                throw new IOException("Expected a conditional cis audit compatible with this genotype QC in "+audit);
            String line;
            while ((line=reader.readLine())!=null) {
                String[] v=line.split("\t",-1);
                if (v.length!=(tagged?13:12)+(fixed?8:0) || v[0].isBlank()) throw new IOException("Invalid conditional cis audit row");
                if(fixed&&!v[tagged?13:12].equals("fixed-null"))throw new IOException("Conditional cis covariance policy differs");
                if (tagged && !v[12].equals(dosageSuffix.substring(1)))
                    throw new IOException("Conditional cis genotype QC differs for "+v[0]+"; regenerate the cis result and audit");
                String[] covariance=fixed?Arrays.copyOfRange(v,v.length-8,v.length):null;
                Trait trait=new Trait(v[6],Integer.parseInt(v[4]),Integer.parseInt(v[5]),v[11],covariance,new HashSet<>());
                if (result.traits.putIfAbsent(v[0],trait)!=null) throw new IOException("Duplicate cis audit trait: "+v[0]);
            }
        }
        try (var input=QDelimitedMatrixSource.openReader(csv)) {
            CsvReader reader=new CsvReader(input);
            reader.setTrimWhitespace(false);
            if (!reader.readRecord() || !Arrays.equals(QPooledConditionalRunner.resultHeader(fixed).split(","),reader.getValues()))
                throw new IOException("Expected conditional cis result header in "+csv);
            while (reader.readRecord()) {
                String[] v=reader.getValues();
                if (v.length!=(fixed?30:22)) throw new IOException("Invalid conditional cis result row");
                if(fixed&&!v[22].equals("fixed-null"))throw new IOException("Conditional cis result covariance policy differs");
                Trait trait=result.traits.get(v[1]);
                if (fixed && trait!=null && !Arrays.equals(trait.covariance,0,trait.covariance.length,v,22,v.length))
                    throw new IOException("Conditional cis covariance evidence differs from audit for "+v[1]);
                if (trait==null || !v[8].equals(fixed?"conditional-fixed-null-pedigree-block-score":"conditional-pedigree-block-score") || !v[9].equals(trait.status)
                    || !v[21].equals(trait.mask) || !trait.ids.add(v[0]))
                    throw new IOException("Inconsistent or duplicate conditional cis result for "+v[1]+": "+v[0]);
            }
        }
        for (var entry:result.traits.entrySet()) {
            if (entry.getValue().signals!=entry.getValue().ids.size())
                throw new IOException("Cis result count differs from audit for "+entry.getKey());
        }
        return result;
    }

    /** Returns locus-local indices in genotype source order. */
    int[] resolve(String trait,String mask,int[] cis,String[] sourceIds) throws IOException {
        Trait result=traits.get(trait);
        if (result==null || !result.status.equals("complete"))
            throw new IOException("A completed conditional cis result is required for "+trait);
        if (!result.mask.equals(mask) || result.eligible!=cis.length)
            throw new IOException("Cis audit mask or candidate count differs for "+trait);
        int[] indices=new int[result.signals];
        int n=0;
        Set<String> matched=new HashSet<>();
        for (int i=0;i<cis.length;i++) {
            String id=sourceIds[cis[i]];
            if (result.ids.contains(id)) {
                if (!matched.add(id)) throw new IOException("Ambiguous cis SNP ID: "+id);
                indices[n++]=i;
            }
        }
        if (n!=indices.length) throw new IOException("Cis signal missing from trait's eligible cis window: "+trait);
        return indices;
    }
}
