#include "stelar/core.hpp"
#include <cmath>
#include <iostream>
#include <numeric>
#include <random>

using namespace stelar;
namespace {
void ensure(bool value, const std::string &message) {
    if (!value)
        throw std::runtime_error(message);
}
void compare_weights(CandidateSpace &space, const Observations &observations, Config cfg) {
    std::vector<Id> ids(space.splits.size());
    std::iota(ids.begin(), ids.end(), 0);
    const auto values = cuda_weights(space, observations, ids, cfg);
    ensure(values.size() == ids.size(), "CUDA result length");
    for (size_t i = 0; i < ids.size(); ++i) {
        const auto &s = space.splits[i];
        const Score expected = split_weight(space.sets, s.left, s.right, observations);
        ensure(values[i] == expected, "CUDA weight mismatch at split " + std::to_string(i) + ": " +
                                          score_string(values[i]) + " versus " +
                                          score_string(expected));
    }
}
void small_and_multicopy(Config cfg) {
    Registry registry;
    std::vector<Tree> genes;
    for (const std::string input : {"(((a,b),(c,d)),(e,(f,g)));", "((a,b),(a,(c,d)))D;",
                                    "((a,b,c),((d,e),f),g);", "(((a,b,c),(d,e)),(f,g));"})
        genes.push_back(parse_newick(input, registry, true, false));
    // Frequency deduplication and polytomies must both agree with CPU scoring.
    const Tree first = genes[0], second = genes[1];
    genes.push_back(first);
    genes.push_back(second);
    auto observations = build_observations(genes);
    CandidateSpace space(registry.size());
    const uint32_t states = 2187; // every 3-colouring of seven species
    for (uint32_t state = 0; state < states; ++state) {
        Bits a, b;
        uint32_t s = state;
        for (Id x = 0; x < registry.size(); ++x) {
            uint32_t colour = s % 3;
            s /= 3;
            if (colour == 1)
                a = set_union(a, singleton(x));
            else if (colour == 2)
                b = set_union(b, singleton(x));
        }
        if (a.empty() || b.empty())
            continue;
        space.add_split(space.add_cluster(set_union(a, b)), space.add_cluster(a),
                        space.add_cluster(b));
    }
    cfg.gpu_batch_size = 73;
    compare_weights(space, observations, cfg);
    cfg.gpu_batch_size = 0;
    cfg.gpu_batches = 11;
    compare_weights(space, observations, cfg);
    cfg.gpu_batches = 0;
    cfg.no_gpu_batch = true;
    compare_weights(space, observations, cfg);
    cfg.no_gpu_batch = false;
    cfg.score_type = "int128";
    cfg.gpu_batch_size = 91;
    compare_weights(space, observations, cfg);
    auto focus = make_cuda_focus(observations, registry.size(), cfg);
    ensure(bool(focus), "CUDA focus unavailable");
    for (Id x = 0; x < registry.size(); ++x) {
        std::vector<Id> selected;
        for (Id y = registry.size(); y-- > 0;)
            if (y != x)
                selected.push_back(y);
        auto actual = focus->focus(x, selected),
             expected = cpu_focus(observations, registry.size(), x, selected);
        ensure(actual.pair == expected.pair, "CUDA unordered global pair orientation differs");
        ensure(actual.sister == expected.sister, "CUDA sister focus differs");
        // Test cache reuse as well as non-sorted selected species.
        auto reused = focus->focus(x, selected);
        ensure(reused.pair == actual.pair && reused.sister == actual.sister,
               "CUDA focused cache reuse");
        if (selected.size() > 3) {
            selected.resize(3);
            actual = focus->focus(x, selected);
            expected = cpu_focus(observations, registry.size(), x, selected);
            ensure(actual.pair == expected.pair && actual.sister == expected.sister,
                   "CUDA selected-cache replacement");
        }
    }
    std::cout << "CUDA 64/128 weights, batch controls, multicopy/polytomy frequency and focused "
                 "support parity passed\n";
}
void wide_score(Config cfg) {
    constexpr size_t n = 200000;
    CandidateSpace space(n);
    Bits a = full_set(n / 2), b = set_difference(full_set(n), a);
    Id left = space.add_cluster(a), right = space.add_cluster(b);
    space.add_split(space.root, left, right);
    Observations observations;
    observations.child_sets = {observations.sets.intern(a), observations.sets.intern(b)};
    observations.partitions.push_back({0, 2, UINT32_MAX});
    Score expected = split_weight(space.sets, left, right, observations);
    ensure(expected > Score(UINT64_MAX), "synthetic overflow oracle did not exceed uint64");
    compare_weights(space, observations, cfg);
    std::cout << "CUDA true >64-bit score parity passed (" << score_string(expected) << ")\n";
}
void similarity_and_boundaries(Config cfg) {
    ensure(cfg.gpu_sim_cap_mb == 0, "CUDA similarity should default to available VRAM");
    Registry registry;
    for (int i = 0; i < 201; ++i)
        registry.add("t" + std::to_string(i));
    std::vector<Tree> components;
    for (const std::string input : {"(((t0,t63),(t64,t127)),(t128,(t129,t200)));",
                                    "((t0,t64,t129),(t63,(t128,t200)));", "((t127,t128),t200);"})
        components.push_back(parse_newick(input, registry, false, false));
    // Binary Euler RMQ and unresolved-polytomy LCA matrices both have exact
    // integer numerators/denominators and therefore bit-identical doubles.
    const Matrix expected = triplet_matrix(components, registry.size(), cfg, false);
    Matrix actual;
    cfg.gpu_tile = 3;
    ensure(cuda_triplet_matrix(components, registry.size(), cfg, actual),
           "CUDA matrix unavailable");
    ensure(actual.values == expected.values,
           "CUDA matrix differs from CPU at species-word boundaries");
    Matrix reused(registry.size());
    std::fill(reused.values.begin(), reused.values.end(), -1.0);
    const double *reused_storage = reused.values.data();
    ensure(cuda_triplet_matrix(components, registry.size(), cfg, reused),
           "CUDA matrix unavailable for preallocated output");
    ensure(reused.values.data() == reused_storage,
           "CUDA similarity replaced an already sized output matrix");
    ensure(reused.values == expected.values,
           "CUDA similarity retained stale values in a reused output matrix");
    cfg.gpu_sim_cap_mb = 1;
    Matrix capped;
    ensure(cuda_triplet_matrix(components, registry.size(), cfg, capped),
           "CUDA matrix with explicit staging cap unavailable");
    ensure(capped.values == expected.values,
           "explicit CUDA similarity staging cap changed scores");
    std::string oversized = "(";
    for (int i = 0; i < 4000; ++i) {
        if (i) oversized += ',';
        oversized += "t0";
    }
    oversized += ");";
    Tree oversized_tree = parse_newick(oversized, registry, false, false);
    cfg.gpu_strict = false;
    bool memory_rejected = false;
    try {
        (void)triplet_matrix({oversized_tree}, registry.size(), cfg, true);
    } catch (const CudaMemoryError &) {
        memory_rejected = true;
    }
    ensure(memory_rejected, "CUDA similarity memory exhaustion silently fell back to CPU");
    cfg.gpu_strict = true;
    cfg.gpu_sim_cap_mb = 0;
    std::vector<Tree> genes = components;
    genes.push_back(parse_newick("((t0,t63),(t0,(t64,t200)))D;", registry, false, false));
    auto observations = build_observations(genes);
    CandidateSpace candidates(registry.size());
    for (const auto &t : components)
        candidates.add_tree(t);
    compare_weights(candidates, observations, cfg);
    auto focus = make_cuda_focus(observations, registry.size(), cfg);
    std::vector<Id> selected = {200, 129, 128, 127, 64, 63, 0};
    for (Id x : {Id(1), Id(64), Id(200)}) {
        auto sel = selected;
        sel.erase(std::remove(sel.begin(), sel.end(), x), sel.end());
        auto a = focus->focus(x, sel), e = cpu_focus(observations, registry.size(), x, sel);
        ensure(a.pair == e.pair && a.sister == e.sister,
               "CUDA focus boundary or absent-species mismatch");
    }
    std::cout << "CUDA similarity, absent species and 64/128/200 word-boundary parity passed\n";
}
void cross_tree(Config cfg) {
    CandidateSpace base(7);
    for (unsigned mask = 1; mask < 128; ++mask) {
        Bits set{mask};
        base.add_cluster(set);
    }
    CandidateSpace cpu = base, gpu = base;
    Config host = cfg;
    host.compute = Config::CPU;
    host.threads = 4;
    cpu.add_cross(host);
    cfg.gpu_dp_cap = 32;
    gpu.add_cross(cfg);
    ensure(cpu.splits.size() == gpu.splits.size(), "GPU cross-tree split count");
    for (size_t i = 0; i < cpu.splits.size(); ++i) {
        const auto &a = cpu.splits[i];
        const auto &b = gpu.splits[i];
        ensure(a.parent == b.parent && a.left == b.left && a.right == b.right,
               "GPU cross-tree exact IDs/order");
    }
    std::cout << "CUDA cross-tree exact subset/residual, bounded tiles and deterministic order "
                 "parity passed\n";
}
void streamed_focus(Config cfg) {
    // Sparse high-ID sets force the focus index past the 1 MiB resident cap
    // without retaining gene-tree objects or allocating an n^3 tensor.
    Observations o;
    Id ab = o.sets.intern(Bits{3});
    for (Id i = 0; i < 200; ++i) {
        Id out = o.sets.intern(singleton(190000 + i));
        o.partitions.push_back({o.child_sets.size(), 2, 3});
        o.child_sets.push_back(ab);
        o.child_sets.push_back(out);
    }
    cfg.gpu_treewalk_cap_mb = 1;
    auto gpu = make_cuda_focus(o, 200000, cfg);
    for (Id x : {Id(190000), Id(190050), Id(190199)}) {
        std::vector<Id> selected = {1, 0, 190025, 190099};
        auto a = gpu->focus(x, selected), b = cpu_focus(o, 200000, x, selected);
        ensure(a.pair == b.pair && a.sister == b.sister, "streamed GPU focus differs from CPU");
    }
    std::vector<Id> queries = {190000, 190050, 190000, 190199, 190198};
    const std::vector<Id> selected = {1, 0, 190025, 190099};
    for (int pass = 0; pass < 2; ++pass) {
        auto answers = gpu->focus_batch(queries, selected);
        ensure(answers.size() == queries.size(), "staged batch focus result length");
        for (size_t i = 0; i < queries.size(); ++i) {
            auto expected = cpu_focus(o, 200000, queries[i], selected);
            ensure(answers[i].pair == expected.pair && answers[i].sister == expected.sister,
                   "staged I1 batched focus or posting cache differs from CPU");
        }
    }
    std::cout << "CUDA bounded nonresident focused-support staging parity passed\n";
}
void batched_focus(Config cfg) {
    for (Intersection mode : {Intersection::I1, Intersection::I2}) {
        cfg.intersection = mode;
        for (size_t n : {size_t(100), size_t(101), size_t(2000)}) {
            Registry registry;
            for (size_t i = 0; i < n; ++i)
                registry.add("t" + std::to_string(i));
            std::vector<Tree> genes;
            for (const auto *text : {
                     "(((t0,t1)S,(t63,t64)S)S,(t7,(t99,t81)S)S)S;",
                     "((t1,t0)S,(t1,(t64,t5)S)S)D;",
                     "(t0,t1,t63,(t64,t81)S)S;"})
                genes.push_back(parse_newick(text, registry, false, false));
            genes.push_back(genes[0]);
            auto o = build_observations(genes, mode);
            auto gpu = make_cuda_focus(o, n, cfg);
            ensure(bool(gpu), "batched focus factory failed");
            std::vector<Id> queries;
            const std::vector<Id> base = {81, 1, 2, 5, 6, 42, 1};
            for (size_t i = 0; i < 143; ++i)
                queries.push_back(base[i % base.size()]);
            std::vector<Id> selected = {Id(n - 1), 64, 0, 63, 7, 9, 3};
            for (int pass = 0; pass < 3; ++pass) {
                if (pass == 1)
                    selected.resize(4);
                if (pass == 2)
                    std::reverse(selected.begin(), selected.end());
                auto answers = gpu->focus_batch(queries, selected);
                ensure(answers.size() == queries.size(), "batch result count or duplicates lost");
                for (size_t i = 0; i < queries.size(); ++i) {
                    const auto expected = cpu_focus(o, n, queries[i], selected);
                    ensure(answers[i].n == n && answers[i].selected == selected &&
                               answers[i].pair == expected.pair &&
                               answers[i].sister == expected.sister,
                           "batched focus boundary/order/polytomy differs from CPU");
                }
                for (Id x : base) {
                    const auto scalar = gpu->focus(x, selected);
                    const auto expected = cpu_focus(o, n, x, selected);
                    ensure(scalar.pair == expected.pair && scalar.sister == expected.sister,
                           "scalar focus changed after batched cache replacement");
                }
            }
            ensure(gpu->focus_batch({}, selected).empty(), "empty query batch");
            const auto empty = gpu->focus_batch({1, 1, 5}, {});
            ensure(empty.size() == 3 && empty[0].pair.empty() && empty[2].sister.empty(),
                   "empty selected batch");
            bool rejected = false;
            try {
                gpu->focus_batch({1}, {0, 0});
            } catch (const std::invalid_argument &) {
                rejected = true;
            }
            ensure(rejected, "batch accepted duplicate selected species");
            rejected = false;
            try {
                gpu->focus_batch({0}, {0, 1});
            } catch (const std::invalid_argument &) {
                rejected = true;
            }
            ensure(rejected, "batch accepted focus species inside selected backbone");
            rejected = false;
            try {
                gpu->focus_batch({Id(n)}, {});
            } catch (const std::out_of_range &) {
                rejected = true;
            }
            ensure(rejected, "batch accepted invalid focus species");
            if (mode == Intersection::I2)
                ensure(o.sets.arena.empty(), "I2 batched focus created persistent bitsets");
        }
        // A small cap forces internal query tiling even when the caller sends
        // many queries; replacing the smaller earlier cache must stay bounded.
        Registry registry;
        for (size_t i = 0; i < 2000; ++i)
            registry.add("t" + std::to_string(i));
        auto gene = parse_newick("((t500,t501)S,(t0,(t63,t139)S)S)S;", registry, false, false);
        auto o = build_observations({gene}, mode);
        cfg.gpu_treewalk_cap_mb = 1;
        auto gpu = make_cuda_focus(o, 2000, cfg);
        std::vector<Id> selected(140), queries = {500, 501, 502, 500, 550};
        std::iota(selected.begin(), selected.end(), 0);
        std::reverse(selected.begin(), selected.end());
        const auto answers = gpu->focus_batch(queries, selected);
        for (size_t i = 0; i < queries.size(); ++i) {
            auto expected = cpu_focus(o, 2000, queries[i], selected);
            ensure(answers[i].pair == expected.pair && answers[i].sister == expected.sister,
                   "1 MiB query tile differs from CPU");
        }
        selected.resize(300);
        std::iota(selected.begin(), selected.end(), 0);
        bool rejected = false;
        try {
            gpu->focus_batch({500}, selected);
        } catch (const std::runtime_error &) {
            rejected = true;
        }
        ensure(rejected, "oversized focused result ignored memory cap");
        cfg.gpu_treewalk_cap_mb = 512;
    }
    std::cout << "CUDA I1/I2 bounded batched focus, duplicates, 100/101/2000 taxa and cap parity passed\n";
}
} // namespace
int main() {
    try {
        std::string reason;
        if (!cuda_available(&reason)) {
            std::cerr << "SKIP: " << reason << '\n';
            return 77;
        }
        Config cfg;
        cfg.compute = Config::GPU;
        cfg.gpu_strict = true;
        cfg.quiet = true;
        cfg.threads = 4;
        small_and_multicopy(cfg);
        wide_score(cfg);
        similarity_and_boundaries(cfg);
        cross_tree(cfg);
        streamed_focus(cfg);
        batched_focus(cfg);
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "CUDA parity failure: " << e.what() << '\n';
        return 1;
    }
}
