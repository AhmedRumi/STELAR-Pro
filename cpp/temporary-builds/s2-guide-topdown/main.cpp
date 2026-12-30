#include "scopes.hpp"
namespace stelar {
static void add_experimental_candidates(CandidateSpace &c, const std::vector<Tree> &g,
                                         const Registry &r, const Config &cfg) {
#if STELAR_EXPERIMENT_GUIDE
    scope_experiment::add_candidates(c,g,r,cfg,scope_experiment::Kind::GUIDE_BOUNDED);
#else
    scope_experiment::add_candidates(c,g,r,cfg,scope_experiment::Kind::TOP_DOWN);
#endif
}
static void add_experimental_candidates(CandidateSpace &c, std::vector<Tree> &&g,
                                         const Registry &r, const Config &cfg) {
#if STELAR_EXPERIMENT_GUIDE
    scope_experiment::add_candidates(c,std::move(g),r,cfg,scope_experiment::Kind::GUIDE_BOUNDED);
#else
    scope_experiment::add_candidates(c,std::move(g),r,cfg,scope_experiment::Kind::TOP_DOWN);
#endif
}
}
#define add_s4_candidates add_experimental_candidates
#include "../../src/main.cpp"
#undef add_s4_candidates
