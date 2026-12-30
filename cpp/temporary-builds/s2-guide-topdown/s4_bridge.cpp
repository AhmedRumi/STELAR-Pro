// Isolated translation unit: reuse the exact current production algorithms,
// including their compact source access, without adding experimental APIs to
// production. This object replaces (not supplements) the ordinary s4.o here.
#include "../../src/s4.cpp"
#include "scopes.hpp"

namespace stelar::scope_experiment {
namespace {
struct ScopedSource {
    const CompactComponents &components;
    const std::vector<Bits> &masks;
    size_t size() const { return components.size(); }
    size_t leaves(size_t c) const { return components.leaves(c); }
    const Tree &tree(size_t c, Tree &scratch) const { return components.tree(c, scratch); }
    Bits missing(size_t c) const { return masks.at(c); }
    const std::vector<Tree> *list() const { return nullptr; }
};
}
SimilarityMatrix compact_similarity(const CompactComponents &components, size_t n,
                                     const Config &cfg) {
    return similarity_from(CompactSource(components,n),n,cfg,true);
}
std::vector<std::vector<Id>> compact_anchors(const CompactComponents &components,
    const std::vector<Bits> &masks, const SimilarityMatrix &matrix, const NearestLists *lists,
    const Config &cfg, CompletionStats *stats) {
    return anchors_of(ScopedSource{components,masks},matrix,true,cfg,stats,lists,
                      completion_list_width());
}
}
