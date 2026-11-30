import stelarx.Config;
import stelarx.cluster.ClusterTable;
import stelarx.dp.BipartitionSplit;
import stelarx.dp.DPTable;
import stelarx.hash.PrefixHashArrays;
import stelarx.hash.TaxonHasher;
import stelarx.partition.PartitionTable;
import stelarx.pro.UniqueTaxonSubtreeHashes;
import stelarx.taxon.TaxonRegistry;
import stelarx.tree.Tree;
import stelarx.tree.TreeParser;
import stelarx.util.Threading;
import stelarx.weight.WeightTable;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

/** Unchanged production Java oracle for physical-outside polytomy admission. */
public final class JavaPolytomyReference {
    public static void main(String[] args) throws Exception {
        if (args.length != 2) {
            throw new IllegalArgumentException("Usage: JavaPolytomyReference genes.trees output.json");
        }
        Config cfg = Config.getInstance();
        cfg.setComputeMode(Config.ComputeMode.CPU);
        cfg.setThreadCount(1);
        Threading.start(1);
        try {
            TaxonRegistry registry = new TaxonRegistry();
            List<Tree> genes = TreeParser.parseGeneTrees(args[0], registry, true);
            TaxonHasher hasher = new TaxonHasher(registry.size(), 2, 0xDEADBEEFCAFEL);
            PrefixHashArrays genePrefix = new PrefixHashArrays(genes, hasher);
            UniqueTaxonSubtreeHashes geneHashes = new UniqueTaxonSubtreeHashes(genes, hasher);
            PartitionTable parts = new PartitionTable(genes, genePrefix, geneHashes);
            int binary = 0, poly = 0, outside = -1;
            for (PartitionTable.Entry entry : parts.entries()) {
                if (entry.exemplar.d > 3) {
                    ++poly;
                    outside = entry.exemplar.sizes[entry.exemplar.d - 1];
                } else {
                    ++binary;
                }
            }
            List<Tree> guides = List.of(TreeParser.parseSpeciesTreeNewick("((A,B),(C,D));", registry));
            PrefixHashArrays guidePrefix = new PrefixHashArrays(guides, hasher);
            UniqueTaxonSubtreeHashes guideHashes = new UniqueTaxonSubtreeHashes(guides, hasher);
            ClusterTable clusters = new ClusterTable(guides, guidePrefix, registry.size(), guideHashes);
            DPTable dp = new DPTable(guides, guidePrefix, clusters, guideHashes);
            WeightTable weights = new WeightTable(dp, parts, clusters, guides, genes);
            if (dp.getSplits(dp.getRootHash()).size() != 1) {
                throw new AssertionError("Expected exactly one supplied root split");
            }
            BipartitionSplit root = dp.getSplits(dp.getRootHash()).iterator().next();
            long weight = weights.getScore(root);
            String json = "{\n"
                + "  \"engine\": \"unchanged production Java classes, CPU\",\n"
                + "  \"fixture\": \"(((A,B)S,C,D)S,A)D;\",\n"
                + "  \"candidate_split\": \"AB|CD\",\n"
                + "  \"leaf_occurrences\": " + genes.get(0).leafCount + ",\n"
                + "  \"species\": " + registry.size() + ",\n"
                + "  \"partitions\": " + parts.size() + ",\n"
                + "  \"binary_partitions\": " + binary + ",\n"
                + "  \"polytomy_partitions\": " + poly + ",\n"
                + "  \"polytomy_outside_species\": " + outside + ",\n"
                + "  \"root_split_score\": " + weight + "\n}\n";
            Files.writeString(Path.of(args[1]), json);
            System.out.print(json);
            if (parts.size() != 2 || binary != 1 || poly != 1 || outside != 1 || weight != 2) {
                throw new AssertionError("Java oracle did not match expected physical-outside result");
            }
        } finally {
            Threading.shutdown();
        }
    }
}
