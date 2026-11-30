#pragma once
#include "stelar/core.hpp"

namespace stelar::scope_experiment {
enum class Kind { GUIDE_BOUNDED, TOP_DOWN };
// The minimum override exists only for independent small scope tests.
void adjust_scopes(const std::vector<Tree> &, std::vector<Tree> &, const Tree &,
                   const std::vector<Id> &, size_t, const Config &, Kind, size_t minimum = 4);
void add_candidates(CandidateSpace &, const std::vector<Tree> &, const Registry &,
                    const Config &, Kind);
} // namespace stelar::scope_experiment
