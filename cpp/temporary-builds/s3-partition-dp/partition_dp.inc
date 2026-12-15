// The same local candidate/scoring recipe is shared by the backbone and each
// partition. Observations always come from restricted ORIGINAL tagged genes.
// Completion joins supply candidate splits, exactly as in production S2/S3;
// their weight evidence remains the restricted original genes.
// Genes: the gene trees, or their compact form once S3 has released them.
template <class Genes>
InferenceResult subset_triplet_dp(const Genes &genes,
                                  const CompactComponents &components,
                                  const Registry &registry,
                                  const std::vector<Id> &selected,
                                  const Config &cfg) {
    return backbone_dp(genes, components, registry, selected, cfg);
}

// Append the local DP result without refreshing or replacing the fixed backbone.
// The caller attaches this root to its original edge and refreshes once all
// disjoint groups have been attached, exactly as in production grouped UPGMA.
Id append_partition(GreedyTree &target, const Tree &source,
                    const std::vector<Id> &selected) {
    std::vector<Id> mapped(source.nodes.size(), none);
    for (Id id : source.postorder()) {
        const Node &node = source.nodes[id];
        if (node.child == none) {
            if (node.taxon >= selected.size())
                throw std::runtime_error("Invalid partition species identifier");
            mapped[id] = target.leaf(selected[node.taxon]);
        } else {
            Id left = node.child, right = source.nodes[left].next;
            if (right == none || source.nodes[right].next != none)
                throw std::runtime_error("S3 partition DP needs binary candidates");
            mapped[id] = target.joint(mapped[left], mapped[right]);
        }
    }
    return mapped.at(source.root);
}

template <class Genes>
Id partition_triplet_dp(GreedyTree &target, const Genes &genes,
                        const CompactComponents &components,
                        const Registry &registry, const std::vector<Id> &selected,
                        const Config &cfg) {
    if (selected.empty())
        throw std::invalid_argument("Cannot infer an empty partition");
    if (selected.size() == 1)
        return target.leaf(selected[0]);
    if (selected.size() == 2) {
        Id left = target.leaf(selected[0]);
        Id right = target.leaf(selected[1]);
        return target.joint(left, right);
    }
    log(cfg, "S3 partition triplet DP: " + std::to_string(selected.size()) + " taxa");
    InferenceResult inferred = subset_triplet_dp(genes, components, registry, selected, cfg);
    return append_partition(target, inferred.tree, selected);
}
