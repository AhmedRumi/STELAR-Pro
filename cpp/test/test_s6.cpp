// Standalone white-box parity tests. Include the translation unit so placement
// deltas and incremental NNI counts can be tested without a public test API.
#include "../src/s6.cpp"
#include <cassert>
#include <iostream>
#include <set>

using namespace stelar;

namespace {
Score fixed_score(const GreedyTree &tree, const Observations &observations) {
    SetPool sets;
    std::vector<Id> clusters(tree.nodes.size(), none);
    Score total = 0;
    for (Id id : tree.postorder) {
        const GreedyNode &node = tree.nodes[id];
        if (node.leaf())
            clusters[id] = sets.intern(singleton(node.taxon));
        else {
            clusters[id] = sets.intern(
                set_union(sets.bits(clusters[node.left]), sets.bits(clusters[node.right])));
            total += split_weight(sets, clusters[node.left], clusters[node.right], observations);
        }
    }
    return total;
}

uint64_t direct_triplet(const Observations &observed, Id a, Id b, Id c) {
    uint64_t result = 0;
    for (const Observation &part : observed.partitions)
        for (uint32_t i = 0; i < part.children; ++i) {
            Bits paired = observed.sets.bits(observed.child_sets[part.offset + i]);
            if (!contains(paired, a) || !contains(paired, b))
                continue;
            for (uint32_t j = 0; j < part.children; ++j)
                if (i != j && contains(observed.sets.bits(observed.child_sets[part.offset + j]), c))
                    result += part.frequency;
        }
    return result;
}

void check_deltas_and_colours() {
    Registry registry;
    std::vector<Tree> genes;
    genes.push_back(parse_newick("(((a,b)S,(a,c)S)D,((d,e)S,f)S)S;", registry));
    genes.push_back(parse_newick("((a,(b,c)S)S,((d,e)S,f)S)S;", registry));
    genes.push_back(genes.back());
    genes.push_back(parse_newick("((a,b,c)S,(d,e,f)S)S;", registry));
    Observations observations = build_observations(genes);
    std::vector<Id> identity(registry.size());
    std::iota(identity.begin(), identity.end(), 0);
    GreedyTree tree(registry.size());
    Tree initial = parse_newick("((a,b),c);", registry, false);
    tree.import(initial, identity);
    Id x = registry.find("d");
    Focus focused = cpu_focus(observations, registry.size(), x, tree.leaves);
    JavaRandom rng(12345);
    locate(tree, x, focused, rng);
    Score before = fixed_score(tree, observations);
    std::vector<std::pair<Id, Score>> stack{{tree.root, 0}};
    while (!stack.empty()) {
        auto [id, prefix] = stack.back();
        stack.pop_back();
        const GreedyNode &node = tree.nodes[id];
        Score predicted = prefix + node.pair;
        GreedyTree copy = tree;
        Id parent = copy.nodes[id].parent;
        Id leaf = copy.leaf(x), joint = copy.joint(id, leaf);
        copy.nodes[joint].parent = parent;
        if (parent == none)
            copy.root = joint;
        else if (copy.nodes[parent].left == id)
            copy.nodes[parent].left = joint;
        else
            copy.nodes[parent].right = joint;
        copy.refresh();
        assert(fixed_score(copy, observations) - before == predicted);
        if (!node.leaf()) {
            stack.emplace_back(node.right, prefix + node.right_delta + tree.nodes[node.left].pair);
            stack.emplace_back(node.left, prefix + node.left_delta + tree.nodes[node.right].pair);
        }
    }
    GreedyTree full(registry.size());
    full.import(parse_newick("(((a,b),c),(d,(e,f)));", registry, false), identity);
    ColourIndex index(observations, registry.size());
    ColourState<uint16_t> narrow(index);
    ColourState<uint32_t> wide(index);
    for (int repeat = 0; repeat < 10; ++repeat)
        for (Id id : full.postorder) {
            const GreedyNode &p = full.nodes[id];
            if (p.leaf())
                continue;
            for (int side = 0; side < 2; ++side) {
                Id child = side ? p.right : p.left, c = side ? p.left : p.right;
                if (full.nodes[child].leaf())
                    continue;
                Id a = full.nodes[child].left, b = full.nodes[child].right;
                GroupScores expected{{0, 0, 0}};
                for (uint32_t ai = full.nodes[a].lo; ai < full.nodes[a].hi; ++ai)
                    for (uint32_t bi = full.nodes[b].lo; bi < full.nodes[b].hi; ++bi)
                        for (uint32_t ci = full.nodes[c].lo; ci < full.nodes[c].hi; ++ci) {
                            Id ta = full.leaves[ai], tb = full.leaves[bi], tc = full.leaves[ci];
                            expected[0] += direct_triplet(observations, ta, tb, tc);
                            expected[1] += direct_triplet(observations, ta, tc, tb);
                            expected[2] += direct_triplet(observations, tb, tc, ta);
                        }
                assert(narrow.groups(full, a, b, c) == expected);
                assert(wide.groups(full, a, b, c) == expected);
            }
        }
}

void check_group_matrices() {
    Registry registry;
    std::vector<Tree> components;
    components.push_back(parse_newick("((a,b),(c,(d,(e,f))));", registry));
    components.push_back(parse_newick("(((a,e),d),(c,(b,f)));", registry));
    components.push_back(components.front());
    components.push_back(parse_newick("(a,c);", registry, false));
    std::vector<std::vector<Id>> groups{{0, 2, 4}, {1, 3, 5}};
    Config cfg;
    cfg.quiet = true;
    cfg.compute = Config::CPU;
    auto matrices = partition_matrices(components, groups, registry.size(), cfg);
    for (size_t g = 0; g < groups.size(); ++g) {
        std::vector<int> map(registry.size(), -1);
        for (Id i = 0; i < groups[g].size(); ++i)
            map[groups[g][i]] = i;
        std::vector<Tree> restricted;
        for (const Tree &source : components) {
            Tree tree = restrict_tree(source, map);
            if (tree.leaves.size() >= 3)
                restricted.push_back(std::move(tree));
        }
        Matrix reference = triplet_matrix(restricted, groups[g].size(), cfg, false);
        for (size_t i = 0; i < reference.values.size(); ++i)
            assert(reference.values[i] == matrices[g].values[i]);
    }
}

std::vector<std::string> candidate_splits(const CandidateSpace &space) {
    auto name = [&](Id id) {
        std::string result;
        for (Id taxon : space.sets.member_ids(id))
            result += std::to_string(taxon) + ",";
        return result;
    };
    std::vector<std::string> result;
    for (const Split &split : space.splits) {
        std::string left = name(split.left), right = name(split.right);
        if (left > right)
            left.swap(right);
        result.push_back(name(split.parent) + ":" + left + "|" + right);
    }
    return result;
}

void check_completion_streaming() {
    Registry registry;
    std::vector<Tree> components;
    for (const char *source : {"((a,b),(c,d));", "((b,e),(a,f));", "((c,f),(d,g));"})
        components.push_back(parse_newick(source, registry));
    const Bits all_taxa = full_set(registry.size());
    for (Tree &component : components) {
        component.scoped = true;
        component.missing = set_difference(all_taxa, component.taxa());
    }
    const std::vector<Tree> original = components;
    // Cross multiple bounded completion batches and preserve duplicate evidence.
    for (size_t i = components.size(); i < 270; ++i)
        components.push_back(original[i % original.size()]);
    std::vector<Id> selected(registry.size());
    std::iota(selected.begin(), selected.end(), 0);
    Config cfg;
    cfg.compute = Config::CPU;
    cfg.quiet = true;
    cfg.threads = 4;
    for (Intersection mode : {Intersection::I1, Intersection::I2}) {
        cfg.intersection = mode;
        // Independent, unstreamed corrected recipe: complete all proposals,
        // retain every synthetic split, then append the global guide last.
        std::vector<Tree> completed = components;
        Matrix matrix = triplet_matrix(completed, selected.size(), cfg, false);
        auto rows = sorted_rows(matrix, cfg);
        CandidateSpace expected(selected.size(), mode), filtered(selected.size(), mode);
        for (Tree &component : completed) {
            complete_tree(component, rows, selected.size(), true);
            expected.add_tree(component, false);
            filtered.add_tree(component, true);
        }
        Tree guide = upgma(std::move(matrix), cfg);
        expected.add_tree(guide, false);
        filtered.add_tree(guide, true);
        assert(expected.splits.size() > filtered.splits.size());
        CandidateSpace streamed(selected.size(), mode);
        auto retained = backbone_guides(components, selected, registry.size(), cfg, &streamed);
        assert(retained.empty()); // Production retains compact sets, no proposal graphs.
        assert(candidate_splits(streamed) == candidate_splits(expected));
        assert(streamed.eligible == expected.eligible);
        assert(streamed.sets.records.size() == expected.sets.records.size());
        for (size_t i = 0; i < original.size(); ++i)
            assert(newick(components[i], registry, true) == newick(original[i], registry, true));
        cfg.threads = 1;
        CandidateSpace serial(selected.size(), mode);
        backbone_guides(components, selected, registry.size(), cfg, &serial);
        assert(candidate_splits(serial) == candidate_splits(expected));
        cfg.threads = 4;
    }
}

void check_parallel_group_trees() {
    Registry registry;
    Tree base = parse_newick("((a,b),(c,(d,e)));", registry);
    for (const char *name : {"f", "g", "h", "i", "j", "k", "l", "m", "n", "o"})
        registry.add(name);
    std::vector<Id> identity(registry.size());
    std::iota(identity.begin(), identity.end(), 0);
    GreedyTree initial(registry.size());
    initial.import(base, identity);
    const auto edges = initial.preorder;
    std::vector<std::vector<Id>> groups(edges.size());
    groups[0] = {5, 6, 7, 8}; // Root plus descendant edges exercise attachment order.
    groups[1] = {9};
    groups[2] = {10, 11};
    groups[4] = {12, 13, 14};
    std::vector<Matrix> matrices;
    for (const auto &group : groups) {
        matrices.emplace_back(group.size() >= 3 ? group.size() : 0);
        for (size_t a = 0; a < matrices.back().n; ++a)
            for (size_t b = 0; b < a; ++b)
                matrices.back().set(a, b, double((a + b) % 3));
    }
    GreedyTree expected = initial;
    for (size_t i = 0; i < groups.size(); ++i)
        if (!groups[i].empty())
            attach_partition(expected, edges[i], group_upgma(expected, groups[i], matrices[i]));
    expected.refresh();
    Config cfg;
    cfg.quiet = true;
    for (int threads : {1, 4}) {
        cfg.threads = threads;
        auto sources = matrices;
        GreedyTree actual = initial;
        assert(attach_partition_groups(actual, groups, edges, sources, cfg) == 4);
        for (const Matrix &released : sources)
            assert(released.values.empty());
        actual.refresh();
        assert(newick(actual.export_tree(), registry) == newick(expected.export_tree(), registry));
        assert(actual.nodes.size() == expected.nodes.size());
        for (size_t i = 0; i < actual.nodes.size(); ++i) {
            assert(actual.nodes[i].left == expected.nodes[i].left);
            assert(actual.nodes[i].right == expected.nodes[i].right);
            assert(actual.nodes[i].parent == expected.nodes[i].parent);
            assert(actual.nodes[i].taxon == expected.nodes[i].taxon);
        }
    }
}

std::string balanced(Id first, Id end) {
    if (first + 1 == end)
        return "s" + std::to_string(first);
    Id middle = first + (end - first) / 2;
    return "(" + balanced(first, middle) + "," + balanced(middle, end) + ")";
}

void check_full_path(Intersection mode) {
    Registry registry;
    std::vector<Tree> genes;
    genes.push_back(parse_newick(balanced(0, 129) + ";", registry));
    genes.push_back(genes.front());
    const std::string original = newick(genes.front(), registry, true);
    Config serial;
    serial.intersection = mode;
    serial.compute = Config::CPU;
    serial.quiet = true;
    serial.seed = 0xDEADBEEFCAFE;
    serial.rounds = 2;
    serial.threads = 1;
    auto one = generate_s6(genes, registry, serial);
    Config parallel = serial;
    parallel.threads = 3;
    auto three = generate_s6(genes, registry, parallel);
    parallel.threads = 16;
    auto sixteen = generate_s6(genes, registry, parallel);
    auto observed = build_observations(genes, serial.intersection, parallel.threads);
    observed.sets.freeze();
    auto reused = generate_s6(genes, registry, parallel, &observed);
    Observations incompatible(serial.intersection == Intersection::I2 ? Intersection::I1
                                                                     : Intersection::I2);
    bool rejected = false;
    try {
        generate_s6(genes, registry, serial, &incompatible);
    } catch (const std::invalid_argument &) {
        rejected = true;
    }
    assert(rejected);
    assert(one.size() == 2 && three.size() == 2 && sixteen.size() == 2);
    for (size_t round = 0; round < one.size(); ++round) {
        assert(one[round].binary());
        assert(one[round].leaves.size() == registry.size());
        assert(cardinality(one[round].taxa()) == registry.size());
        assert(newick(one[round], registry) == newick(three[round], registry));
        assert(newick(one[round], registry) == newick(sixteen[round], registry));
        assert(newick(one[round], registry) == newick(reused[round], registry));
    }
    assert(newick(genes.front(), registry, true) == original);
    Config cross = serial;
    cross.rounds = 1;
    cross.cross_tree = true;
    auto recombined = generate_s6(genes, registry, cross);
    assert(recombined.size() == 1 && recombined[0].leaves.size() == registry.size());
}
} // namespace

int main() {
    for (auto [n, expected] : std::vector<std::pair<size_t, int>>{
             {1, 20}, {99, 85}, {100, 86}, {101, 86}, {200, 128},
             {201, 128}, {2000, 510}, {2001, 510}, {1000000, 19951}})
        assert(nni_move_limit(n) == expected);
    Config workers;
    workers.threads = 32;
    assert(nni_worker_count(99, workers) == 1);
    assert(nni_worker_count(100, workers) == 16);
    workers.threads = 7;
    assert(nni_worker_count(2000, workers) == 7);
    Config gpu_budget;
    assert(gpu_budget.gpu_treewalk_cap_mb == 0);
    assert(gpu_budget.gpu_occupancy == .75);
    check_deltas_and_colours();
    check_group_matrices();
    check_completion_streaming();
    check_parallel_group_trees();
    check_full_path(Intersection::I1);
    check_full_path(Intersection::I2);
    std::cout << "S3 tests passed: insertion deltas, multicopy/polytomy colour scores, "
                 "one-pass group matrices, completion-join admission, bounded streaming, "
                 "parallel group UPGMA, observation reuse, >100-species rounds and thread determinism\n";
}
