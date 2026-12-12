// S2's triplet similarity from the flat forest (CPU row blocks; with --gpu the
// CUDA row tiles) against triplet_matrix, as raw doubles, on random
// multi-copy trees: binary, with polytomies, with unary nodes, with many
// copies of a species, with species missing from most trees, DISCO components
// of random gene families, and budgets small enough that every tile and batch
// path runs. Without --gpu also the other stages of the s2 candidate
// preparation against their n x n forms: completion from nearest-species
// lists against the rank table of sorted_rows, UPGMA over rows in id order
// against upgma(Matrix), and the s2 driver against these forms put together.
//   test_s2sim [--gpu] [--scratch DIR] [rounds]
#include "stelar/core.hpp"
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>

using namespace stelar;
namespace {
void ensure(bool value, const std::string &message) {
    if (!value)
        throw std::runtime_error(message);
}
using Rng = std::mt19937_64;
size_t pick(Rng &rng, size_t bound) {
    return std::uniform_int_distribution<size_t>(0, bound - 1)(rng);
}
// A random rooted tree over the given leaf species. shape 0: random joins of
// two subtrees; 1: caterpillar; 2: joins of two to five subtrees; 3: as 0 with
// unary nodes on some edges.
Tree random_tree(Rng &rng, const std::vector<Id> &species, int shape) {
    Tree tree;
    std::vector<Id> roots;
    for (Id taxon : species)
        roots.push_back(tree.add_leaf(taxon));
    if (roots.empty())
        return tree;
    while (roots.size() > 1) {
        const size_t arity = shape == 2 ? std::min(roots.size(), 2 + pick(rng, 4)) : 2;
        std::vector<Id> children;
        for (size_t i = 0; i < arity; ++i) {
            const size_t at = shape == 1 && i == 0 ? roots.size() - 1 : pick(rng, roots.size());
            children.push_back(roots[at]);
            roots.erase(roots.begin() + at);
        }
        Id joined = tree.add_internal(children, pick(rng, 3) ? SPECIATION : DUPLICATION);
        if (shape == 3 && pick(rng, 4) == 0)
            joined = tree.add_internal({joined});
        roots.push_back(joined);
    }
    tree.root = roots[0];
    tree.index();
    return tree;
}
// Event tags as the tagger gives them: a node whose children share a species
// is a duplication, every other node a speciation.
void tag_events(Tree &tree) {
    std::vector<Bits> below(tree.nodes.size());
    for (Id u : tree.postorder()) {
        Node &node = tree.nodes[u];
        if (node.child == none) {
            below[u] = singleton(node.taxon);
            continue;
        }
        bool shared = false;
        Bits all;
        for (Id child : tree.children(u)) {
            shared = shared || intersection_size(all, below[child]) > 0;
            all = set_union(all, below[child]);
            Bits().swap(below[child]);
        }
        node.event = shared ? DUPLICATION : SPECIATION;
        below[u] = std::move(all);
    }
}
// A tree whose leaf order is the given order: neighbouring subtrees are
// joined at random places. With species in increasing id the scans of the
// similarity can step over whole blocks of leaves.
Tree ordered_tree(Rng &rng, const std::vector<Id> &species) {
    Tree tree;
    std::vector<Id> roots;
    for (Id taxon : species)
        roots.push_back(tree.add_leaf(taxon));
    if (roots.empty())
        return tree;
    while (roots.size() > 1) {
        const size_t at = pick(rng, roots.size() - 1);
        const Id joined = tree.add_internal({roots[at], roots[at + 1]});
        roots[at] = joined;
        roots.erase(roots.begin() + at + 1);
    }
    tree.root = roots[0];
    tree.index();
    return tree;
}
struct Case {
    std::string name;
    size_t n = 0;
    std::vector<Tree> trees;
};
// kind 0: every tree draws leaves with repetition from all species (heavy
// duplication); 1: single-copy subsets (losses), sizes from tiny to complete;
// 2: a few species carry most copies; 3: most species occur in few trees;
// 4: DISCO components of random multi-copy families; 5: such families;
// 6: large trees in species-id order (blocks of leaves are stepped over).
Case random_case(Rng &rng, int kind, size_t n, size_t count) {
    Case result;
    result.n = n;
    result.name = "kind " + std::to_string(kind) + ", " + std::to_string(n) + " species, " +
                  std::to_string(count) + " trees";
    std::vector<Tree> families;
    if (kind == 6) {
        for (size_t t = 0; t < count; ++t) {
            std::vector<Id> leaves;
            for (Id x = 0; x < n; ++x) {
                if (pick(rng, 10) == 0)
                    continue;
                leaves.push_back(x);
                if (pick(rng, 25) == 0)
                    leaves.push_back(Id(pick(rng, n)));
            }
            for (size_t i = 0; i + 1 < leaves.size(); ++i)
                if (pick(rng, 8) == 0)
                    std::swap(leaves[i],
                              leaves[i + 1 + pick(rng, std::min<size_t>(leaves.size() - i - 1, 40))]);
            if (t % 3 == 2)
                std::reverse(leaves.begin(), leaves.end());
            result.trees.push_back(ordered_tree(rng, leaves));
        }
        return result;
    }
    for (size_t t = 0; t < count; ++t) {
        std::vector<Id> leaves;
        const int shape = int(pick(rng, 4));
        if (kind == 1 || kind == 3) {
            std::vector<Id> all(n);
            for (Id x = 0; x < n; ++x)
                all[x] = x;
            std::shuffle(all.begin(), all.end(), rng);
            size_t size = kind == 3 ? std::min(n, pick(rng, 6)) : pick(rng, n + 1);
            if (pick(rng, 5) == 0)
                size = n;
            leaves.assign(all.begin(), all.begin() + size);
            if (kind == 3 && n > 3)
                for (Id x = 0; x < 3; ++x) // three species present nearly everywhere
                    if (std::find(leaves.begin(), leaves.end(), x) == leaves.end())
                        leaves.push_back(x);
        } else {
            const size_t size = pick(rng, 3 * n + 2);
            for (size_t i = 0; i < size; ++i)
                leaves.push_back(kind == 2 && pick(rng, 3) ? Id(pick(rng, std::min<size_t>(n, 3)))
                                                          : Id(pick(rng, n)));
        }
        std::shuffle(leaves.begin(), leaves.end(), rng);
        families.push_back(random_tree(rng, leaves, kind >= 4 ? 0 : shape));
        if (kind >= 4)
            tag_events(families.back());
    }
    if (kind == 5) { // the tagged families themselves, binary, at least two leaves
        for (auto &family : families)
            if (family.leaves.size() >= 2)
                result.trees.push_back(std::move(family));
    } else if (kind == 4) {
        Config quiet;
        quiet.quiet = true;
        quiet.threads = 2;
        std::vector<Tree> usable;
        for (auto &family : families)
            if (family.leaves.size() >= 2)
                usable.push_back(std::move(family));
        result.trees = decompose(usable, n, pick(rng, 2) ? Scope::LINEAGE : Scope::DUPLICATION,
                                 quiet)
                           .trees;
    } else
        result.trees = std::move(families);
    return result;
}
SimilarityMatrix copy_of(const Matrix &matrix) {
    SimilarityMatrix result(matrix.n);
    if (!matrix.values.empty())
        std::memcpy(result.values.data(), matrix.values.data(),
                    matrix.values.size() * sizeof(double));
    return result;
}
void same(const Matrix &expected, const SimilarityMatrix &actual, const std::string &what) {
    ensure(expected.n == actual.n && expected.values.size() == actual.values.size(),
           what + ": matrix size");
    if (expected.values.empty())
        return;
    if (std::memcmp(expected.values.data(), actual.values.data(),
                    expected.values.size() * sizeof(double)) == 0)
        return;
    for (size_t a = 0, at = 0; a < expected.n; ++a)
        for (size_t b = a + 1; b < expected.n; ++b, ++at)
            if (std::memcmp(&expected.values[at], &actual.values[at], sizeof(double)) != 0) {
                char text[160];
                std::snprintf(text, sizeof text, ": pair (%zu, %zu) is %a, triplet_matrix gives %a",
                              a, b, actual.values[at], expected.values[at]);
                throw std::runtime_error(what + text);
            }
}
struct Counters {
    size_t cases = 0, comparisons = 0, matrices = 0, cells = 0, wide = 0, tiled = 0, batched = 0,
           refused = 0;
};
void check_case(const Case &input, bool gpu, Rng &rng, Counters &counters) {
    Config cfg;
    cfg.quiet = true;
    cfg.compute = Config::CPU;
    cfg.threads = 3;
    const Matrix expected = triplet_matrix(input.trees, input.n, cfg, false);
    ++counters.cases;
    counters.cells += expected.values.size();
    const SimForest forest = build_sim_forest(input.trees, input.n, 2);
    ensure(forest.exact() && forest.packed(), input.name + ": small sums expected");
    size_t pairs = 0;
    for (const auto &tree : input.trees)
        if (tree.leaves.size() >= 3)
            pairs += tree.leaves.size() * (tree.leaves.size() - 1) / 2;
    ensure(forest.pairs == pairs, input.name + ": pair count of the forest");
    auto reset = [] { sim_hooks = SimHooks(); };
    same(expected, similarity_matrix_reference(input.trees, input.n, cfg),
         input.name + ", reference");
    // CPU: default blocks, one row per block, many rows per block, separate
    // 64-bit sums, one and several workers, and the public entry point.
    for (int variant = 0; variant < 6; ++variant) {
        reset();
        Config run = cfg;
        run.threads = variant == 1 ? 1 : 4;
        if (variant == 2)
            sim_hooks.cpu_buffer_bytes = 1;
        if (variant == 3)
            sim_hooks.cpu_buffer_bytes = uint64_t(1) << 26;
        if (variant == 4)
            sim_hooks.wide = true;
        const SimilarityMatrix actual = variant == 5
                                            ? similarity_matrix(input.trees, input.n, run, false)
                                            : sim_forest_matrix(forest, run);
        same(expected, actual, input.name + ", CPU variant " + std::to_string(variant));
        ++counters.matrices;
    }
    reset();
    if (!gpu)
        return;
    Config device = cfg;
    device.compute = Config::GPU;
    device.gpu_strict = true;
    const size_t largest = forest.trees() ? size_t(forest.offsets[1] - forest.offsets[0]) : 0;
    const size_t whole = forest.species.size() * 8 + forest.trees() * 16;
    // A budget in which the largest tree and the longest row still fit.
    size_t longest = 0;
    for (size_t a = 0; a + 1 < input.n; ++a)
        longest = std::max(longest, (input.n - 1 - a) * 24 +
                                        size_t(forest.rows[a + 1] - forest.rows[a]) * 8);
    const size_t smallest = std::max<size_t>(64, 2 * (largest * 8 + 16) + 2 * longest);
    for (int variant = 0; variant < 9; ++variant) {
        reset();
        Config run = device;
        run.gpu_tile = variant == 1 ? 0 : variant == 2 ? 1 : variant == 3 ? 3 : 512;
        if (variant == 4)
            sim_hooks.wide = true;
        if (variant == 5 || variant == 8) // the trees no longer fit half of the budget
            sim_hooks.gpu_budget_bytes = smallest + pick(rng, smallest / 4 + 1);
        if (variant == 6) { // whole forest resident, small tiles by bytes
            sim_hooks.gpu_budget_bytes = std::max(smallest, 2 * whole + 4 * longest);
            sim_hooks.gpu_tile_bytes = 1 + pick(rng, 3 * longest + 1);
        }
        if (variant == 7) {
            sim_hooks.gpu_budget_bytes = smallest;
            sim_hooks.wide = true;
        }
        if (variant == 8)
            run.gpu_tile = 2;
        SimilarityMatrix actual;
        bool done = true;
        if (variant == 0)
            actual = similarity_matrix(input.trees, input.n, run);
        else {
            SimForest used = build_sim_forest(input.trees, input.n, 2);
            done = cuda_sim_matrix(used, run, actual);
        }
        ensure(done, input.name + ": CUDA similarity unavailable");
        same(expected, actual, input.name + ", CUDA variant " + std::to_string(variant));
        ++counters.matrices;
        if (forest.trees() && input.n >= 2) {
            ensure(sim_stats.cuda, input.name + ": the CUDA path did not run");
            counters.wide += !sim_stats.packed;
            counters.tiled += sim_stats.tiles > 1;
            counters.batched += sim_stats.batches > 1;
        }
    }
    // Below the largest tree the device refuses, as triplet_matrix does: an
    // exhausted device is not a request to compute on the CPU.
    if (largest >= 3) {
        for (bool strict : {true, false}) {
            reset();
            sim_hooks.gpu_budget_bytes = largest * 8;
            Config run = device;
            run.gpu_strict = strict;
            bool refused = false;
            try {
                (void)similarity_matrix(input.trees, input.n, run);
            } catch (const CudaMemoryError &) {
                refused = true;
            }
            ensure(refused, input.name + ": a tree above the budget must be refused");
        }
        ++counters.refused;
    }
    reset();
}
// Sums that need more than 32 bits: 120 copies of every species in most trees
// put the denominators above 2^32, so the forest chooses 64-bit sums itself.
void wide_sums(bool gpu, Counters &counters) {
    Rng rng(7);
    const size_t n = 9;
    std::vector<Id> all(n);
    for (Id x = 0; x < n; ++x)
        all[x] = x;
    std::vector<Tree> trees;
    const Tree comb = random_tree(rng, all, 1), other = random_tree(rng, all, 0);
    std::vector<Id> copies;
    for (int i = 0; i < 120; ++i)
        for (Id x = 0; x < n; ++x)
            copies.push_back(x);
    const Tree heavy = random_tree(rng, copies, 0);
    for (int i = 0; i < 800; ++i)
        trees.push_back(i % 3 ? heavy : i % 2 ? comb : other);
    Config cfg;
    cfg.quiet = true;
    cfg.compute = Config::CPU;
    cfg.threads = 4;
    const SimForest forest = build_sim_forest(trees, n, 4);
    const Matrix expected = triplet_matrix(trees, n, cfg, false);
    const bool wide = !forest.packed();
    same(expected, sim_forest_matrix(forest, cfg), "wide sums, CPU");
    ensure(sim_stats.packed == !wide, "wide sums: cell choice of the CPU path");
    ++counters.matrices;
    uint64_t largest = 0;
    {
        std::vector<uint64_t> denominators(n * n, 0);
        for (const auto &tree : trees) {
            const uint64_t k = tree.leaves.size();
            std::vector<uint64_t> occurrences(n, 0);
            for (Id x : tree.leaves)
                ++occurrences[x];
            for (size_t a = 0; a < n; ++a)
                for (size_t b = a + 1; b < n; ++b)
                    denominators[a * n + b] += occurrences[a] * occurrences[b] * (k - 2);
        }
        for (uint64_t value : denominators)
            largest = std::max(largest, value);
    }
    ensure(largest <= forest.bound, "wide sums: a denominator exceeds the forest's bound");
    ensure(largest > UINT32_MAX && wide, "wide sums: the case must need more than 32 bits");
    if (gpu) {
        Config device = cfg;
        device.compute = Config::GPU;
        device.gpu_strict = true;
        same(expected, similarity_matrix(trees, n, device), "wide sums, CUDA");
        ensure(sim_stats.cuda && !sim_stats.packed, "wide sums: cell choice of the CUDA path");
        ++counters.matrices;
    }
    ++counters.cases;
}
Registry numbered(size_t n) {
    Registry registry;
    for (size_t x = 0; x < n; ++x)
        registry.add("s" + std::to_string(x));
    return registry;
}
void upgma_identity(Rng &rng, size_t rounds, Counters &counters) {
    size_t trees = 0, species = 0;
    auto check = [&](const Matrix &matrix, const std::string &what) {
        const Registry registry = numbered(matrix.n);
        Config cfg;
        cfg.quiet = true;
        cfg.threads = 1;
        const std::string expected = newick(upgma(matrix, cfg), registry);
        // one worker; several workers; several workers with every row
        // scanned and updated in blocks of one species, and of four
        const size_t standard = upgma_split_rows;
        for (int variant = 0; variant < 4; ++variant) {
            cfg.threads = variant == 3 ? 3 : variant ? 4 : 1;
            upgma_split_rows = variant == 2 ? 2 : variant == 3 ? 16 : standard;
            const bool equal = newick(upgma(copy_of(matrix), cfg), registry) == expected;
            upgma_split_rows = standard;
            ensure(equal, "UPGMA differs from upgma(Matrix): " + what + ", variant " +
                              std::to_string(variant));
            ++counters.comparisons;
        }
        ++trees;
        species += matrix.n;
    };
    for (size_t round = 0; round < rounds; ++round) {
        const size_t n = round < 6 ? round : 2 + pick(rng, round % 9 == 0 ? 700 : 60);
        Matrix matrix(n);
        const int kind = int(round % 4);
        // 0: distinct values; 1: a few values, ties everywhere; 2: all equal;
        // 3: similarities of random trees (ties as they occur in practice).
        if (kind == 3 && n >= 3) {
            Config cfg;
            cfg.quiet = true;
            cfg.compute = Config::CPU;
            matrix = triplet_matrix(random_case(rng, 1 + int(pick(rng, 2)) * 2, n, 3 + pick(rng, 20))
                                        .trees,
                                    n, cfg, false);
        } else
            for (double &value : matrix.values)
                value = kind == 0 ? double(pick(rng, 1 << 30)) / double(1 << 30)
                        : kind == 1 ? double(pick(rng, 4)) / 4.0
                                    : 0.5;
        check(matrix, "kind " + std::to_string(kind) + ", " + std::to_string(n) + " species");
    }
    // Many small matrices over two or three values: equal similarities at
    // every merge, so the position rule and the stale rule decide the tree.
    for (size_t round = 0; round < 40 * rounds; ++round) {
        Matrix matrix(3 + pick(rng, 14));
        const size_t levels = 2 + pick(rng, 2);
        for (double &value : matrix.values)
            value = double(pick(rng, levels)) / 2.0;
        check(matrix, "ties, " + std::to_string(matrix.n) + " species");
    }
    std::cout << "UPGMA over rows in id order equals upgma(Matrix): " << trees << " matrices, "
              << species << " species: PASS\n";
}
// Completion from the nearest-species lists (and the search when no listed
// species is in the tree) against the n x n rank table: the same completed
// trees, for list widths from 1 (nearly always a search) to all species.
void completion_identity(Rng &rng, size_t rounds, Counters &counters) {
    Config cfg;
    cfg.quiet = true;
    cfg.compute = Config::CPU;
    cfg.threads = 3;
    size_t inputs = 0, insertions = 0, searches = 0, hits = 0;
    for (size_t round = 0; round < rounds; ++round) {
        const bool scoped = round % 3 != 0;
        const size_t n = 4 + pick(rng, round % 5 == 0 ? 90 : 20);
        Case input = random_case(rng, scoped ? 4 : 1, n, 2 + pick(rng, 25));
        std::vector<Tree> trees;
        for (auto &tree : input.trees)
            if (tree.root != none)
                trees.push_back(std::move(tree));
        if (trees.empty())
            continue;
        const Registry registry = numbered(n);
        const Matrix matrix = triplet_matrix(trees, n, cfg, false);
        const auto rows = sorted_rows(matrix, cfg);
        std::vector<std::string> expected;
        for (Tree tree : trees) {
            complete_tree(tree, rows, n, scoped);
            expected.push_back(newick(tree, registry));
        }
        const SimilarityMatrix packed = copy_of(matrix);
        for (size_t width : {size_t(1), size_t(2), size_t(7), size_t(64), n}) {
            CompletionStats stats;
            const auto anchors = completion_anchors(trees, packed, scoped, cfg, &stats, width);
            for (size_t t = 0; t < trees.size(); ++t) {
                Tree tree = trees[t];
                complete_tree_anchored(tree, anchors[t], n, scoped);
                ensure(newick(tree, registry) == expected[t],
                       input.name + ": completion from the nearest " + std::to_string(width) +
                           " species differs from the rank table");
            }
            ensure(stats.list_hits + stats.searches == stats.insertions,
                   input.name + ": completion counts");
            ensure(width < n || stats.searches == 0, input.name + ": a full list needs no search");
            insertions += stats.insertions;
            searches += stats.searches;
            hits += stats.list_hits;
            ++counters.comparisons;
        }
        ++inputs;
    }
    ensure(insertions && searches && hits, "completion paths were not exercised");
    std::cout << "Completion from nearest-species lists equals the rank table: " << inputs
              << " inputs, " << insertions << " insertions (" << hits << " from the lists, "
              << searches << " by search): PASS\n";
}
bool same_space(const CandidateSpace &a, const CandidateSpace &b) {
    if (a.sets.records.size() != b.sets.records.size() || a.eligible != b.eligible ||
        a.splits.size() != b.splits.size() || a.root != b.root)
        return false;
    for (size_t i = 0; i < a.splits.size(); ++i)
        if (a.splits[i].parent != b.splits[i].parent || a.splits[i].left != b.splits[i].left ||
            a.splits[i].right != b.splits[i].right)
            return false;
    for (Id id = 0; id < a.sets.records.size(); ++id)
        if (a.sets.count(id) != b.sets.count(id) || a.sets.member_ids(id) != b.sets.member_ids(id))
            return false;
    return true;
}
// The s2 driver against the n x n stages put together (triplet_matrix, the
// rank table, complete_tree, upgma(Matrix)): the same candidate space and the
// same completed trees, for lineage and duplication scopes.
void driver_identity(Rng &rng, size_t rounds, const std::string &scratch, Counters &counters) {
    Config cfg;
    cfg.quiet = true;
    cfg.compute = Config::CPU;
    cfg.threads = 3;
    size_t inputs = 0, components = 0, completed = 0;
    auto slurp = [](const std::string &path) {
        std::ifstream in(path);
        std::stringstream text;
        text << in.rdbuf();
        return text.str();
    };
    for (size_t round = 0; round < rounds; ++round) {
        const size_t n = 5 + pick(rng, round % 4 == 0 ? 70 : 18);
        Case input = random_case(rng, 5, n, 2 + pick(rng, 30));
        std::vector<Tree> genes = std::move(input.trees);
        if (genes.empty())
            continue;
        const Registry registry = numbered(n);
        for (Scope scope : {Scope::LINEAGE, Scope::DUPLICATION}) {
            auto disco = decompose(genes, n, scope, cfg);
            CandidateSpace expected(n, Intersection::I2);
            std::string expected_dump;
            if (!disco.trees.empty()) {
                Matrix matrix = triplet_matrix(disco.trees, n, cfg, false);
                const auto rows = sorted_rows(matrix, cfg);
                const Tree guide = upgma(std::move(matrix), cfg);
                for (Tree &tree : disco.trees) {
                    completed += cardinality(tree.missing) > 0;
                    complete_tree(tree, rows, n, true);
                    expected.add_tree(tree, false);
                    expected_dump += newick(tree, registry) + "\n";
                }
                expected.add_tree(guide, false);
                components += disco.trees.size();
            }
            Config run = cfg;
            run.threads = 1 + int(pick(rng, 4));
            run.dump_completed = scratch + "/s2driver-completed.txt";
            CandidateSpace actual(n, Intersection::I2);
            add_s4_candidates(actual, genes, registry, run, scope);
            ensure(same_space(expected, actual),
                   input.name + ": the s2 driver gives another candidate space");
            ensure(slurp(run.dump_completed) == expected_dump,
                   input.name + ": the s2 driver completes other trees");
            ++counters.comparisons;
        }
        ++inputs;
    }
    std::remove((scratch + "/s2driver-completed.txt").c_str());
    ensure(components && completed, "the s2 driver test met no incomplete component");
    std::cout << "s2 driver equals the n x n stages: " << inputs << " inputs, " << components
              << " components (" << completed << " completed): PASS\n";
}
} // namespace

int main(int argc, char **argv) {
    try {
        bool gpu = false;
        size_t rounds = 60;
        std::string scratch = ".";
        for (int i = 1; i < argc; ++i) {
            if (std::string(argv[i]) == "--gpu")
                gpu = true;
            else if (std::string(argv[i]) == "--scratch" && i + 1 < argc)
                scratch = argv[++i];
            else
                rounds = std::stoul(argv[i]);
        }
        if (gpu) {
            std::string reason;
            if (!cuda_available(&reason)) {
                std::cerr << "SKIP: " << reason << '\n';
                return 77;
            }
        }
        Counters counters;
        Rng rng(20261203);
        // Degenerate inputs first: no species, one, two, no tree, tiny trees.
        for (size_t n : {size_t(0), size_t(1), size_t(2), size_t(3), size_t(5)}) {
            Case empty;
            empty.n = n;
            empty.name = "no trees, " + std::to_string(n) + " species";
            check_case(empty, gpu, rng, counters);
            if (n >= 2) {
                Case tiny = random_case(rng, 1, n, 6);
                for (auto &tree : tiny.trees)
                    if (tree.leaves.size() > 2 && pick(rng, 2))
                        tree = random_tree(rng, {0, 1}, 0);
                tiny.name = "tiny trees, " + std::to_string(n) + " species";
                check_case(tiny, gpu, rng, counters);
            }
        }
        const size_t sizes[] = {3, 4, 7, 16, 33, 64, 65, 130, 257};
        for (size_t round = 0; round < rounds; ++round) {
            const int kind = round % 6 == 5 ? 6 : int(round % 6);
            const size_t n = kind == 6 ? 200 + pick(rng, 400)
                                       : sizes[pick(rng, sizeof sizes / sizeof *sizes)];
            const size_t count = 1 + pick(rng, n > 100 ? 12 : 40);
            check_case(random_case(rng, kind, n, count), gpu, rng, counters);
        }
        wide_sums(gpu, counters);
        if (!gpu) {
            driver_identity(rng, 2 * rounds, scratch, counters);
            completion_identity(rng, 4 * rounds, counters);
            upgma_identity(rng, 2 * rounds, counters);
        }
        std::cout << "S2 triplet similarity from the flat forest equals triplet_matrix bit for bit: "
                  << counters.cases << " inputs, " << counters.matrices << " matrices, "
                  << counters.cells << " species pairs";
        if (gpu) {
            std::cout << "; CUDA runs with several tiles " << counters.tiled
                      << ", with several tree batches " << counters.batched
                      << ", with 64-bit sums " << counters.wide
                      << ", refusals below the largest tree " << counters.refused;
            ensure(counters.tiled && counters.batched && counters.wide && counters.refused,
                   "a CUDA path was not exercised");
        }
        std::cout << ": PASS\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "Similarity test failed: " << e.what() << '\n';
        return 1;
    }
}
