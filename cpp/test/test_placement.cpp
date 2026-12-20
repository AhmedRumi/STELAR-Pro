// Check aggregate placement against the previous explicit triplet-pair oracle.
#include "../src/s6.cpp"
#include <cassert>
#include <iostream>

using namespace stelar;

namespace {
Id aggregate_edge(const GreedyTree &tree, const std::vector<PlacementNodeTotals> &totals,
                  JavaRandom &rng) {
    SignedScore best = 0;
    bool found = false;
    std::vector<Id> ties;
    std::vector<std::pair<Id, SignedScore>> stack{{tree.root, 0}};
    while (!stack.empty()) {
        auto entry = stack.back();
        stack.pop_back();
        Id id = entry.first;
        SignedScore score = entry.second;
        if (!found || score > best) {
            found = true;
            best = score;
            ties.assign(1, id);
        } else if (score == best)
            ties.push_back(id);
        const auto &node = tree.nodes[id];
        if (!node.leaf()) {
            stack.emplace_back(node.right, score + SignedScore(totals[id][2]) -
                                                       SignedScore(totals[id][0]));
            stack.emplace_back(node.left, score + SignedScore(totals[id][1]) -
                                                      SignedScore(totals[id][0]));
        }
    }
    return ties[rng.next_int(static_cast<int>(ties.size()))];
}

void check_placement(Intersection mode, bool gpu) {
    Registry registry;
    std::vector<Tree> genes;
    for (const char *text : {"(((a,b,c)S,(a,d,e)S,(b,f,g)S)S,h)S;",
                             "((((a,b)S,(a,c)S)D,d)S,((e,f)S,(g,h)S)S)S;",
                             "(a,b,c,d,e,f,g,h)S;", "((a,d,e)S,(b,c,f)S,(a,g,h)S)S;",
                             "(((a,b)S,(c,d)S)S,((e,f)S,(g,h)S)S)S;"})
        genes.push_back(parse_newick(text, registry));
    // Exercise observation multiplicities as well as unique partitions.
    genes.push_back(genes[0]);
    genes.push_back(genes[1]);
    Observations observed = build_observations(genes, mode);
    ColourIndex index(observed, registry.size());
    PlacementState<uint16_t> narrow(index);
    PlacementState<uint32_t> wide(index);
    JavaRandom shape_rng(7788);
    for (int trial = 0; trial < 80; ++trial) {
        std::vector<Id> selected(registry.size());
        std::iota(selected.begin(), selected.end(), 0);
        shape_rng.shuffle(selected);
        const size_t m = 3 + trial % 5;
        GreedyTree tree(registry.size());
        std::vector<Id> active;
        for (size_t i = 0; i < m; ++i)
            active.push_back(tree.leaf(selected[i]));
        while (active.size() > 1) {
            size_t first = shape_rng.next_int(static_cast<int>(active.size()));
            Id a = active[first];
            active.erase(active.begin() + first);
            size_t second = shape_rng.next_int(static_cast<int>(active.size()));
            Id b = active[second];
            active.erase(active.begin() + second);
            active.push_back(tree.joint(a, b));
        }
        tree.root = active[0];
        tree.refresh();
        const PlacementIndexView sparse_view{index.taxa, index.parts, index.part_of_child,
                                             index.memberships, index.offsets, index.frequency};
        auto sparse = make_sparse_placement_plan(sparse_view, tree.leaves, placement_branches(tree));
        auto sparse64 = sparse_placement_detail::build<uint64_t>(
            sparse_view, tree.leaves, placement_branches(tree), size_t(256) << 20);
        std::unique_ptr<CudaPlacement> device;
        std::vector<Id> queries(selected.begin() + m, selected.end());
        std::vector<std::vector<PlacementNodeTotals>> device_scores;
        if (gpu) {
            Config cfg;
            cfg.compute = Config::GPU;
            cfg.gpu_strict = true;
            cfg.quiet = true;
            const PlacementIndexView view{index.taxa, index.parts, index.part_of_child,
                                          index.memberships, index.offsets, index.frequency};
            device = make_cuda_placement(view, tree.leaves, placement_branches(tree), cfg);
            assert(device);
            device_scores = device->evaluate(queries);
            assert(device_scores.size() == queries.size());
        }
        for (int repeat = 0; repeat < 2; ++repeat)
            for (size_t at = m; at < selected.size(); ++at) {
                Id x = selected[at];
                Focus focus = cpu_focus(observed, registry.size(), x, tree.leaves);
                auto actual = narrow.evaluate(tree, x);
                assert(actual == sparse->evaluate(x));
                assert(actual == sparse64->evaluate(x));
                assert(actual == wide.evaluate(tree, x));
                if (gpu)
                    assert(actual == device_scores[at - m]);
                for (Id id : tree.postorder) {
                    const auto &node = tree.nodes[id];
                    PlacementNodeTotals expected{{0, 0, 0}};
                    if (!node.leaf()) {
                        const auto &left = tree.nodes[node.left];
                        const auto &right = tree.nodes[node.right];
                        for (uint32_t ai = left.lo; ai < left.hi; ++ai)
                            for (uint32_t bi = right.lo; bi < right.hi; ++bi) {
                                Id a = tree.leaves[ai], b = tree.leaves[bi];
                                expected[0] += focus.support(a, b, x, x);
                                expected[1] += focus.support(x, a, b, x);
                                expected[2] += focus.support(x, b, a, x);
                            }
                    }
                    assert(actual[id] == expected);
                }
                JavaRandom old_rng(331 + trial), new_rng(331 + trial), production_rng(331 + trial);
                const Id expected_edge = locate(tree, x, focus, old_rng);
                assert(expected_edge == aggregate_edge(tree, actual, new_rng));
                const auto ties = placement_edges(tree, actual);
                assert(expected_edge == ties[production_rng.next_int(static_cast<int>(ties.size()))]);
                assert(old_rng.state == new_rng.state);
                assert(old_rng.state == production_rng.state);
            }
        if (gpu) {
            // Replacement batches reuse immutable ranks but never old query scores.
            std::reverse(queries.begin(), queries.end());
            auto replacement = device->evaluate(queries);
            for (size_t q = 0; q < queries.size(); ++q)
                assert(replacement[q] == narrow.evaluate(tree, queries[q]));
        }
    }
    // Zero observations must retain all-edge ties and reuse an empty state.
    Observations empty(mode);
    ColourIndex empty_index(empty, registry.size());
    auto empty_state = make_placement_state(empty_index, 3);
    GreedyTree tree(registry.size());
    tree.root = tree.joint(tree.leaf(0), tree.joint(tree.leaf(1), tree.leaf(2)));
    tree.refresh();
    const PlacementIndexView empty_view{empty_index.taxa, empty_index.parts,
        empty_index.part_of_child, empty_index.memberships, empty_index.offsets, empty_index.frequency};
    auto empty_plan = make_sparse_placement_plan(empty_view, tree.leaves, placement_branches(tree));
    assert(empty_plan->evaluate(3) == empty_state->evaluate(tree, 3));
    for (int repeat = 0; repeat < 5; ++repeat)
        for (const auto &scores : empty_state->evaluate(tree, 3))
            assert((scores == PlacementNodeTotals{{0, 0, 0}}));
}

void check_cuda_tiles() {
    Registry registry;
    for (Id i = 0; i < 84; ++i)
        registry.add("s" + std::to_string(i));
    JavaRandom rng(88441);
    std::vector<Tree> genes;
    for (int family = 0; family < 20; ++family) {
        Tree gene;
        std::vector<Id> active;
        for (Id i = 0; i < registry.size(); ++i)
            active.push_back(gene.add_leaf(i));
        while (active.size() > 1) {
            const size_t a = rng.next_int(static_cast<int>(active.size()));
            const Id left = active[a];
            active.erase(active.begin() + a);
            const size_t b = rng.next_int(static_cast<int>(active.size()));
            const Id right = active[b];
            active.erase(active.begin() + b);
            active.push_back(gene.add_internal({left, right}));
        }
        gene.root = active[0];
        gene.index();
        genes.push_back(std::move(gene));
    }
    std::vector<Id> selected(65);
    std::iota(selected.begin(), selected.end(), 0);
    GreedyTree tree(registry.size());
    std::vector<Id> active;
    for (Id taxon : selected)
        active.push_back(tree.leaf(taxon));
    while (active.size() > 1) {
        const Id b = active.back(); active.pop_back();
        const Id a = active.back(); active.pop_back();
        active.insert(active.begin(), tree.joint(a, b));
    }
    tree.root = active[0];
    tree.refresh();
    for (Intersection mode : {Intersection::I1, Intersection::I2}) {
        const Observations observed = build_observations(genes, mode);
        const ColourIndex index(observed, registry.size());
        auto cpu = make_placement_state(index, selected.size());
        const PlacementIndexView view{index.taxa, index.parts, index.part_of_child,
                                      index.memberships, index.offsets, index.frequency};
        for (int cap : {1, 512}) {
            Config cfg;
            cfg.quiet = true;
            cfg.gpu_strict = true;
            cfg.gpu_treewalk_cap_mb = cap;
            auto device = make_cuda_placement(view, tree.leaves, placement_branches(tree), cfg);
            assert(device);
            for (size_t size : {size_t(1), size_t(600), size_t(3)}) {
                std::vector<Id> queries;
                for (size_t q = 0; q < size; ++q)
                    queries.push_back(65 + (q % 19));
                const auto scores = device->evaluate(queries);
                assert(scores.size() == queries.size());
                for (size_t q = 0; q < queries.size(); ++q)
                    assert(scores[q] == cpu->evaluate(tree, queries[q]));
            }
        }
    }
}

void check_wide_placement(bool gpu) {
    // Stress overlapping observation children and frequencies directly. This
    // isolates >64-bit aggregate reduction without a gigantic input forest.
    constexpr size_t m = 256, copies = 1024;
    GreedyTree tree(m + 1);
    std::vector<Id> active;
    for (Id taxon = 0; taxon < m; ++taxon)
        active.push_back(tree.leaf(taxon));
    while (active.size() > 1) {
        std::vector<Id> next;
        for (size_t at = 0; at < active.size(); at += 2)
            next.push_back(tree.joint(active[at], active[at + 1]));
        active.swap(next);
    }
    tree.root = active[0];
    tree.refresh();
    for (Intersection mode : {Intersection::I1, Intersection::I2}) {
        Observations observed(mode);
        const Id full = observed.sets.intern(full_set(m + 1));
        observed.child_sets.assign(copies, full);
        observed.partitions.push_back({0, copies, UINT32_MAX});
        const ColourIndex index(observed, m + 1);
        auto cpu = make_placement_state(index, m);
        const auto totals = cpu->evaluate(tree, m);
        const PlacementIndexView sparse_view{index.taxa, index.parts, index.part_of_child,
            index.memberships, index.offsets, index.frequency};
        auto sparse = make_sparse_placement_plan(sparse_view, tree.leaves, placement_branches(tree));
        assert(sparse->evaluate(m) == totals);
        const Score factor = Score(UINT32_MAX) * copies * (copies - 1);
        for (Id id : tree.postorder) {
            const GreedyNode &node = tree.nodes[id];
            const Score expected = node.leaf() ? 0 : factor *
                (tree.nodes[node.left].hi - tree.nodes[node.left].lo) *
                (tree.nodes[node.right].hi - tree.nodes[node.right].lo);
            assert((totals[id] == PlacementNodeTotals{{expected, expected, expected}}));
        }
        assert(totals[tree.root][0] > UINT64_MAX);
        if (gpu) {
            Config cfg;
            cfg.quiet = true;
            cfg.gpu_strict = true;
            const PlacementIndexView view{index.taxa, index.parts, index.part_of_child,
                                          index.memberships, index.offsets, index.frequency};
            auto device = make_cuda_placement(view, tree.leaves, placement_branches(tree), cfg);
            assert(device && device->evaluate({m})[0] == totals);
        }
    }
}

void check_64bit_coefficients(bool gpu) {
    // This backbone exceeds the 32-bit coefficient bound and the 16-bit
    // incremental counter limit. Eight overlapping children also make the
    // exact query totals exceed 64 bits without a huge input gene forest.
    constexpr size_t m = 65536, copies = 8;
    GreedyTree tree(m + 1);
    std::vector<Id> active;
    for (Id taxon = 0; taxon < m; ++taxon) active.push_back(tree.leaf(taxon));
    while (active.size() > 1) {
        std::vector<Id> next;
        for (size_t i = 0; i < active.size(); i += 2)
            next.push_back(tree.joint(active[i], active[i + 1]));
        active.swap(next);
    }
    tree.root = active[0];
    tree.refresh();
    Observations observed(Intersection::I2);
    Id full = observed.sets.intern(full_set(m + 1));
    observed.child_sets.assign(copies, full);
    observed.partitions.push_back({0, copies, UINT32_MAX});
    ColourIndex index(observed, m + 1);
    const PlacementIndexView view{index.taxa, index.parts, index.part_of_child,
        index.memberships, index.offsets, index.frequency};
    auto plan = make_sparse_placement_plan(view, tree.leaves, placement_branches(tree));
    assert(std::dynamic_pointer_cast<const SparsePlacementData<uint64_t>>(plan));
    auto totals = plan->evaluate(m);
    const Score factor = Score(copies) * (copies - 1) * UINT32_MAX;
    for (Id id : tree.postorder) {
        const auto &node = tree.nodes[id];
        const Score expected = node.leaf() ? 0 : factor *
            (tree.nodes[node.left].hi - tree.nodes[node.left].lo) *
            (tree.nodes[node.right].hi - tree.nodes[node.right].lo);
        assert((totals[id] == PlacementNodeTotals{{expected, expected, expected}}));
    }
    assert(totals[tree.root][0] > UINT64_MAX);
    if (gpu) {
        Config cfg;
        cfg.gpu_strict = true;
        cfg.quiet = true;
        auto device = make_cuda_placement(view, tree.leaves, placement_branches(tree), cfg);
        assert(device && device->evaluate({m})[0] == totals);
    }
}
// A random rooted gene tree with repeated species, random speciation and
// duplication events and, optionally, unary nodes.
Tree random_gene(JavaRandom &rng, size_t taxa, size_t leaves, bool unary) {
    Tree gene;
    std::vector<Id> active;
    for (size_t i = 0; i < leaves; ++i)
        active.push_back(gene.add_leaf(Id(rng.next_int(int(taxa)))));
    while (active.size() > 1) {
        const size_t a = rng.next_int(int(active.size()));
        const Id left = active[a];
        active.erase(active.begin() + a);
        const size_t b = rng.next_int(int(active.size()));
        const Id right = active[b];
        active.erase(active.begin() + b);
        Id joined = gene.add_internal({left, right}, rng.next_int(3) ? SPECIATION : DUPLICATION);
        if (unary && rng.next_int(4) == 0)
            joined = gene.add_internal({joined}, rng.next_int(2) ? SPECIATION : DUPLICATION);
        active.push_back(joined);
    }
    gene.root = active[0];
    gene.index();
    return gene;
}

GreedyTree random_backbone(JavaRandom &rng, size_t taxa, const std::vector<Id> &species) {
    GreedyTree tree(taxa);
    std::vector<Id> active;
    for (Id s : species)
        active.push_back(tree.leaf(s));
    while (active.size() > 1) {
        const size_t a = rng.next_int(int(active.size()));
        const Id left = active[a];
        active.erase(active.begin() + a);
        const size_t b = rng.next_int(int(active.size()));
        const Id right = active[b];
        active.erase(active.begin() + b);
        active.push_back(tree.joint(left, right));
    }
    tree.root = active[0];
    tree.refresh();
    return tree;
}

// The dense gene-tree tables must reproduce the observation-based totals
// exactly, for multi-copy trees, duplications, unary nodes, repeated
// families, species absent from every tree and trees with < 2 backbone copies.
void check_dense_placement(Intersection mode, bool gpu) {
    JavaRandom rng(424242);
    for (int trial = 0; trial < 120; ++trial) {
        const size_t taxa = 6 + rng.next_int(30);
        Registry registry;
        for (size_t i = 0; i < taxa; ++i)
            registry.add("s" + std::to_string(i));
        std::vector<Tree> genes;
        const int families = 1 + rng.next_int(8);
        for (int f = 0; f < families; ++f)
            genes.push_back(random_gene(rng, taxa - 1, 1 + rng.next_int(int(3 * taxa)), trial % 3 == 0));
        if (trial % 4 == 0)
            genes.push_back(genes[0]);
        const Observations observed = build_observations(genes, mode);
        const ColourIndex index(observed, taxa);
        DenseForest forest;
        assert(make_dense_forest(genes, taxa, 4, forest));
        std::vector<Id> order(taxa);
        std::iota(order.begin(), order.end(), 0);
        rng.shuffle(order);
        const size_t m = 3 + rng.next_int(int(taxa - 4));
        GreedyTree tree = random_backbone(rng, taxa, std::vector<Id>(order.begin(), order.begin() + m));
        const std::vector<Id> queries(order.begin() + m, order.end());
        const auto branches = placement_branches(tree);
        const auto dense = dense_placement_cpu(forest, tree.leaves, branches, queries);
        PlacementState<uint32_t> state(index);
        const PlacementIndexView view{index.taxa, index.parts, index.part_of_child,
                                      index.memberships, index.offsets, index.frequency};
        auto sparse = make_sparse_placement_plan(view, tree.leaves, branches);
        for (size_t q = 0; q < queries.size(); ++q) {
            const auto expected = state.evaluate(tree, queries[q]);
            assert(dense[q] == expected);
            assert(sparse->evaluate(queries[q]) == expected);
        }
        if (gpu) {
            Config cfg;
            cfg.quiet = true;
            cfg.gpu_strict = true;
            auto device = make_cuda_dense_placement(forest, tree.leaves, branches, queries, cfg);
            assert(device);
            assert(device->evaluate(queries) == dense);
            std::vector<Id> reversed(queries.rbegin(), queries.rend());
            const auto again = device->evaluate(reversed);
            for (size_t q = 0; q < queries.size(); ++q)
                assert(again[q] == dense[queries.size() - 1 - q]);
            assert(device->evaluate_reused(queries) == dense);
            const auto &reused = device->evaluate_reused(reversed);
            for (size_t q = 0; q < queries.size(); ++q)
                assert(reused[q] == dense[queries.size() - 1 - q]);
        }
    }
    Registry registry;
    Tree polytomy = parse_newick("((a,b,c)S,d)S;", registry);
    DenseForest forest;
    assert(!make_dense_forest({polytomy}, registry.size(), 1, forest));
}

// Small CUDA budgets split the queries into passes and the trees into chunks.
void check_dense_chunks() {
    JavaRandom rng(97531);
    constexpr size_t taxa = 800, m = 31;
    std::vector<Tree> genes;
    for (int f = 0; f < 40; ++f)
        genes.push_back(random_gene(rng, taxa, 900, f % 5 == 0));
    DenseForest forest;
    assert(make_dense_forest(genes, taxa, 8, forest));
    std::vector<Id> order(taxa);
    std::iota(order.begin(), order.end(), 0);
    rng.shuffle(order);
    GreedyTree tree = random_backbone(rng, taxa, std::vector<Id>(order.begin(), order.begin() + m));
    const std::vector<Id> queries(order.begin() + m, order.end());
    const auto branches = placement_branches(tree);
    const auto expected = dense_placement_cpu(forest, tree.leaves, branches, queries);
    const Observations observed = build_observations(genes, Intersection::I2);
    const ColourIndex index(observed, taxa);
    const PlacementIndexView view{index.taxa, index.parts, index.part_of_child,
                                  index.memberships, index.offsets, index.frequency};
    auto sparse = make_sparse_placement_plan(view, tree.leaves, branches);
    for (size_t q = 0; q < queries.size(); ++q)
        assert(sparse->evaluate(queries[q]) == expected[q]);
    for (int cap : {1, 0}) {
        Config cfg;
        cfg.quiet = true;
        cfg.gpu_strict = true;
        cfg.gpu_treewalk_cap_mb = cap;
        auto device = make_cuda_dense_placement(forest, tree.leaves, branches, queries, cfg);
        assert(device);
        for (size_t begin = 0; begin < queries.size(); begin += 97) {
            const size_t end = std::min(queries.size(), begin + 97);
            const auto scores =
                device->evaluate(std::vector<Id>(queries.begin() + begin, queries.begin() + end));
            for (size_t q = begin; q < end; ++q)
                assert(scores[q - begin] == expected[q]);
        }
        assert(device->evaluate({queries.back(), queries.front()}) ==
               (std::vector<std::vector<PlacementNodeTotals>>{expected.back(), expected.front()}));
        // Reused rows: batches that grow and shrink, forwards and backwards
        // across the passes.
        for (size_t step : {size_t(97), size_t(13), size_t(200), size_t(1)})
            for (int backwards = 0; backwards < 2; ++backwards)
                for (size_t at = 0; at < queries.size(); at += step) {
                    const size_t begin = backwards ? queries.size() - std::min(queries.size(), at + step)
                                                   : at;
                    const size_t end = backwards ? queries.size() - at : std::min(queries.size(), at + step);
                    const auto &scores = device->evaluate_reused(
                        std::vector<Id>(queries.begin() + begin, queries.begin() + end));
                    assert(scores.size() == end - begin);
                    for (size_t q = begin; q < end; ++q)
                        assert(scores[q - begin] == expected[q]);
                }
    }
}
} // namespace

int main(int argc, char **argv) {
    const bool gpu = argc == 2 && std::string(argv[1]) == "--gpu";
    std::string reason;
    if (gpu && !cuda_available(&reason)) {
        std::cerr << "SKIP: " << reason << '\n';
        return 77;
    }
    check_placement(Intersection::I1, gpu);
    check_placement(Intersection::I2, gpu);
    if (gpu)
        check_cuda_tiles();
    check_wide_placement(gpu);
    check_64bit_coefficients(gpu);
    check_dense_placement(Intersection::I1, gpu);
    check_dense_placement(Intersection::I2, gpu);
    if (gpu)
        check_dense_chunks();
    std::cout << "aggregate placement: exact node scores, edge ties, RNG, reuse and dense gene-tree tables pass\n";
}
