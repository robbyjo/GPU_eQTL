/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import gov.nih.eqtl.settest.QVariantSetTable;
import gov.nih.eqtl.settest.QVariantSetTable.SetDefinition;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;

/** Add prespecified windows in file order before phenotype-driven selection. */
final class QConditionalSkatSeeds {
    private final Map<String,List<SetDefinition>> byTrait;

    private QConditionalSkatSeeds(Map<String,List<SetDefinition>> byTrait) {
        this.byTrait=byTrait;
    }

    static QConditionalSkatSeeds load(QeQTLAnalysisConfig config,QVariantSetTable definitions) throws IOException {
        String filename=config.getSkatConditioningWindowsFilename();
        if (filename==null) return new QConditionalSkatSeeds(Map.of());
        Map<String,SetDefinition> windows=new HashMap<>();
        for (SetDefinition window:definitions.sets()) windows.put(window.id(),window);
        Map<String,List<SetDefinition>> byTrait=new LinkedHashMap<>();
        Map<String,Set<String>> seen=new HashMap<>();
        try (var reader=Files.newBufferedReader(Path.of(filename))) {
            if (!"Trait_ID\tSet_ID".equals(reader.readLine()))
                throw new IOException("Prespecified SKAT windows require the TSV header Trait_ID and Set_ID");
            String line;
            int number=1;
            while ((line=reader.readLine())!=null) {
                number++;
                String[] fields=line.split("\t",-1);
                if (fields.length!=2 || fields[0].isBlank() || fields[1].isBlank())
                    throw new IOException("Invalid prespecified SKAT window at line "+number);
                QPooledConditionalRunner.requireDelimited(fields[0]);
                SetDefinition window=windows.get(fields[1]);
                if (window==null) throw new IOException("Unknown prespecified SKAT set at line "+number+": "+fields[1]);
                if (!seen.computeIfAbsent(fields[0],ignored->new HashSet<>()).add(fields[1]))
                    throw new IOException("Duplicate prespecified SKAT trait/window at line "+number);
                byTrait.computeIfAbsent(fields[0],ignored->new ArrayList<>()).add(window);
            }
        }
        if (byTrait.isEmpty()) throw new IOException("Empty prespecified SKAT window file");
        byTrait.replaceAll((trait,sets)->List.copyOf(sets));
        return new QConditionalSkatSeeds(Map.copyOf(byTrait));
    }

    List<SetDefinition> forTrait(String trait) { return byTrait.getOrDefault(trait,List.of()); }

    void requireTraits(Set<String> found) throws IOException {
        if (!found.containsAll(byTrait.keySet())) {
            var missing=new TreeSet<>(byTrait.keySet());
            missing.removeAll(found);
            throw new IOException("Unknown trait in prespecified SKAT windows: "+missing.first());
        }
    }
}
