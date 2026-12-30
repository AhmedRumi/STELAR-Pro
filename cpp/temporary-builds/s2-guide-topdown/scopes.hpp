#pragma once
#include "stelar/core.hpp"
#include "stelar/compact.hpp"

namespace stelar::scope_experiment {
enum class Kind { GUIDE_BOUNDED, TOP_DOWN };
// The minimum override exists only for independent small scope tests.
// Top-down routing by an n x n rank table (sorted_rows or a test's own rows),
// or by the nearest-species lists and the packed similarity matrix of
// production S2 (the same anchors as the rank rows of that matrix). The
// guide-bounded kind reads neither.
void adjust_scopes(const std::vector<Tree> &, std::vector<Tree> &, const Tree &,
                   const std::vector<Id> &, size_t, const Config &, Kind, size_t minimum = 4);
void adjust_scopes(const std::vector<Tree> &, std::vector<Tree> &, const Tree &,
                   const NearestLists &, const SimilarityMatrix &, size_t, const Config &, Kind,
                   size_t minimum = 4);
void add_candidates(CandidateSpace &, const std::vector<Tree> &, const Registry &,
                    const Config &, Kind);
void add_candidates(CandidateSpace &, std::vector<Tree> &&, const Registry &,
                    const Config &, Kind);
// Temporary-only bridge to the current S2 source-backed similarity/anchor code.
SimilarityMatrix compact_similarity(const CompactComponents &, size_t, const Config &);
std::vector<std::vector<Id>> compact_anchors(const CompactComponents &,
    const std::vector<Bits> &, const SimilarityMatrix &, const NearestLists *,
    const Config &, CompletionStats *);
} // namespace stelar::scope_experiment
