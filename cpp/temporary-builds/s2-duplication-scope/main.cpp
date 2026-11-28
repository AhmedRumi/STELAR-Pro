// Isolated experimental entry point. All algorithm and backend objects are
// shared with production; only the S2 completion-scope dispatch is changed.
#include "stelar/core.hpp"

namespace stelar {
static void add_duplication_scope_candidates(CandidateSpace &candidates,
                                              const std::vector<Tree> &genes,
                                              const Registry &registry,
                                              const Config &cfg) {
    log(cfg, "Temporary S2 build: duplication-scope DISCO completion");
    add_s4_candidates(candidates, genes, registry, cfg, Scope::DUPLICATION);
}
} // namespace stelar

// core.hpp is already included, so this substitution affects only the main
// dispatch call, not the core declaration or any separately compiled code.
#define add_s4_candidates add_duplication_scope_candidates
#include "../../src/main.cpp"
#undef add_s4_candidates
