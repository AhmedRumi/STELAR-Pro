// Compile the original translation unit independently. The probe stops at the
// production partition boundary, so all backbone and placement decisions can
// be compared before the experimental group-tree construction begins.
#define generate_s6 production_generate_s6_unused
#include "../../src/s6.cpp"
#undef generate_s6
#include "probe.hpp"

namespace stelar {
PreparedRound production_prepared_round(const std::vector<Tree> &genes,
                                        const Registry &registry,
                                        const Config &cfg) {
    const size_t n = registry.size();
    DiscoResult disco = decompose(genes, n, Scope::DUPLICATION, cfg);
    Observations observed = build_observations(genes);
    JavaRandom random(cfg.seed);
    std::vector<Id> order(n);
    std::iota(order.begin(), order.end(), 0);
    random.shuffle(order);
    size_t m = std::max<size_t>(
        4, std::min(n, static_cast<size_t>(std::sqrt(double(n)) * std::log(double(n)) /
                                           std::log(2.0) / 4.0)));
    PreparedRound result;
    result.selected.assign(order.begin(), order.begin() + m);
    Registry subset;
    for (Id taxon : result.selected)
        subset.add(registry.names[taxon]);
    std::vector<Tree> restricted = restrict_genes(genes, result.selected, n);
    auto guides = backbone_guides(disco.trees, result.selected, n, cfg);
    CandidateSpace candidates(m);
    for (const Tree &guide : guides)
        candidates.add_tree(guide, true);
    if (cfg.cross_tree)
        candidates.add_cross(cfg);
    candidates.finalize();
    Observations backbone_observed = build_observations(restricted);
    InferenceResult inferred = infer(candidates, backbone_observed, subset, cfg);
    GreedyTree backbone(n);
    backbone.import(inferred.tree, result.selected);
    result.backbone = backbone.export_tree();
    auto edges = backbone.preorder;
    std::vector<Id> edge_id(backbone.nodes.size(), none);
    result.groups.resize(edges.size());
    for (Id i = 0; i < edges.size(); ++i)
        edge_id[edges[i]] = i;
    std::unique_ptr<CudaFocus> gpu;
    if (cfg.compute == Config::GPU)
        gpu = make_cuda_focus(observed, n, cfg);
    for (size_t at = m; at < n; ++at) {
        Id taxon = order[at];
        Focus focused = gpu ? gpu->focus(taxon, backbone.leaves)
                            : cpu_focus(observed, n, taxon, backbone.leaves);
        Id edge = locate(backbone, taxon, focused, random);
        result.groups[edge_id[edge]].push_back(taxon);
    }
    return result;
}
} // namespace stelar
