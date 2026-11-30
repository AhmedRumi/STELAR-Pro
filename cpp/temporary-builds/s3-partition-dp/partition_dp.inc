// The same local candidate/scoring recipe is shared by the backbone and each
// partition. Observations always come from restricted ORIGINAL tagged genes.
// Completing a proposal does not create scoring evidence or retag its joins.
InferenceResult subset_triplet_dp(const std::vector<Tree> &genes,
                                  const std::vector<Tree> &components,
                                  const Registry &registry,
                                  const std::vector<Id> &selected,
                                  const Config &cfg) {
    Registry subset;
    for (Id taxon : selected)
        subset.add(registry.names.at(taxon));
    Observations observed(cfg.intersection);
    {
        std::vector<Tree> restricted = restrict_genes(genes, selected, registry.size());
        observed = build_observations(restricted, cfg.intersection);
    } // The scoring forest is no longer needed after exact partition extraction.
    CandidateSpace candidates(selected.size(), cfg.intersection);
    {
        std::vector<Tree> guides = backbone_guides(components, selected, registry.size(), cfg);
        for (const Tree &guide : guides)
            candidates.add_tree(guide, true);
    } // Candidate sets/transitions own their data; release completed node arrays.
    if (cfg.cross_tree)
        candidates.add_cross(cfg);
    candidates.finalize();
    return infer(candidates, observed, subset, cfg);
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

Id partition_triplet_dp(GreedyTree &target, const std::vector<Tree> &genes,
                        const std::vector<Tree> &components,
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
