// Standalone white-box parity tests. Include the translation unit so placement
// deltas and incremental NNI counts can be tested without a public test API.
#include "../src/s6.cpp"
#include <cassert>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <set>
#include <unistd.h>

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
    // The shared state on one and on several workers, always split.
    SharedColourState<uint16_t> shared(index, 4, 0);
    SharedColourState<uint32_t> shared_wide(index, 1, 0);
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
                assert(shared.groups(full, a, b, c) == expected);
                assert(shared_wide.groups(full, a, b, c) == expected);
            }
        }
}

// The previous serial accumulation, kept as the bitwise reference.
using GroupBuckets = std::unordered_map<Id, std::vector<Id>>;

GroupBuckets reference_accumulate(const Tree &source, Id node, const std::vector<int> &group_of,
                               const std::vector<Id> &local_of, const std::vector<uint32_t> &total,
                               std::vector<Matrix> &numerator, std::vector<Matrix> &denominator) {
    const Node &original = source.nodes[node];
    if (original.child == none) {
        int group = group_of[original.taxon];
        if (group < 0 || total[group] < 3)
            return {};
        GroupBuckets one;
        one.emplace(static_cast<Id>(group), std::vector<Id>{local_of[original.taxon]});
        return one;
    }
    Id first = original.child, second = source.nodes[first].next;
    if (second == none || source.nodes[second].next != none)
        throw std::runtime_error("S3 subset-local components must be binary");
    GroupBuckets left =
        reference_accumulate(source, first, group_of, local_of, total, numerator, denominator);
    GroupBuckets right =
        reference_accumulate(source, second, group_of, local_of, total, numerator, denominator);
    if (left.size() < right.size())
        left.swap(right);
    for (auto &entry : right) {
        Id group = entry.first;
        auto found = left.find(group);
        if (found == left.end()) {
            left.emplace(group, std::move(entry.second));
            continue;
        }
        std::vector<Id> &a = found->second;
        std::vector<Id> &b = entry.second;
        double num = double(total[group] - a.size() - b.size());
        double den = double(total[group] - 2);
        Matrix &nums = numerator[group];
        Matrix &dens = denominator[group];
        for (Id i : a)
            for (Id j : b) {
                nums.set(i, j, nums.get(i, j) + num);
                dens.set(i, j, dens.get(i, j) + den);
            }
        if (a.size() < b.size())
            a.swap(b);
        a.insert(a.end(), b.begin(), b.end());
    }
    return left;
}

std::vector<Matrix> reference_partition_matrices(const std::vector<Tree> &components,
                                       const std::vector<std::vector<Id>> &groups, size_t n,
                                       const Config &) {
    std::vector<int> group_of(n, -1);
    std::vector<Id> local_of(n, none);
    std::vector<Matrix> matrices, denominators;
    matrices.reserve(groups.size());
    denominators.reserve(groups.size());
    for (Id g = 0; g < groups.size(); ++g) {
        size_t m = groups[g].size();
        matrices.emplace_back(m >= 3 ? m : 0);
        denominators.emplace_back(m >= 3 ? m : 0);
        if (m < 3)
            continue;
        for (Id i = 0; i < m; ++i) {
            Id taxon = groups[g][i];
            if (group_of[taxon] >= 0)
                throw std::runtime_error("Overlapping S3 partition groups");
            group_of[taxon] = static_cast<int>(g);
            local_of[taxon] = i;
        }
    }
    std::vector<uint32_t> total(groups.size(), 0);
    for (const Tree &source : components) {
        std::fill(total.begin(), total.end(), 0);
        for (Id taxon : source.leaves)
            if (group_of[taxon] >= 0)
                ++total[group_of[taxon]];
        reference_accumulate(source, source.root, group_of, local_of, total, matrices, denominators);
    }
    for (size_t g = 0; g < matrices.size(); ++g) {
        Matrix &num = matrices[g];
        const Matrix &den = denominators[g];
        for (size_t i = 0; i < num.values.size(); ++i)
            num.values[i] = den.values[i] > 0 ? num.values[i] / den.values[i] : 0;
        denominators[g] = Matrix{};
    }
    return matrices;
}


// Random single-copy binary components and disjoint groups, including groups
// below three leaves and species outside every group.
void check_parallel_group_matrices() {
    JavaRandom rng(6061);
    for (int trial = 0; trial < 40; ++trial) {
        const size_t n = 8 + rng.next_int(60);
        std::vector<Tree> components;
        for (int c = 0, count = 1 + rng.next_int(30); c < count; ++c) {
            std::vector<Id> taxa(n);
            std::iota(taxa.begin(), taxa.end(), 0);
            rng.shuffle(taxa);
            Tree tree;
            std::vector<Id> active;
            for (size_t i = 0, size = 1 + rng.next_int(int(n)); i < size; ++i)
                active.push_back(tree.add_leaf(taxa[i]));
            while (active.size() > 1) {
                const size_t a = rng.next_int(int(active.size()));
                const Id left = active[a];
                active.erase(active.begin() + a);
                const size_t b = rng.next_int(int(active.size()));
                const Id right = active[b];
                active.erase(active.begin() + b);
                active.push_back(tree.add_internal({left, right}));
            }
            tree.root = active[0];
            tree.index();
            components.push_back(std::move(tree));
        }
        std::vector<Id> taxa(n);
        std::iota(taxa.begin(), taxa.end(), 0);
        rng.shuffle(taxa);
        std::vector<std::vector<Id>> groups(1 + rng.next_int(6));
        for (Id taxon : taxa)
            if (rng.next_int(5))
                groups[rng.next_int(int(groups.size()))].push_back(taxon);
        Config cfg;
        cfg.quiet = true;
        cfg.threads = 1 + trial % 8;
        const auto expected = reference_partition_matrices(components, groups, n, cfg);
        const auto actual = partition_matrices(components, groups, n, cfg);
        assert(actual.size() == expected.size());
        for (size_t g = 0; g < groups.size(); ++g)
            assert(actual[g].n == expected[g].n && actual[g].values == expected[g].values);
    }
}

// The shared NNI state against the per-worker colour state on random
// multi-copy families, along arbitrary sequences of evaluations.
void check_shared_colour_state() {
    JavaRandom rng(51515);
    for (int trial = 0; trial < 12; ++trial) {
        const size_t taxa = 10 + rng.next_int(50);
        std::vector<Tree> genes;
        for (int f = 0, families = 1 + rng.next_int(12); f < families; ++f) {
            Tree gene;
            std::vector<Id> active;
            for (int i = 0, leaves = 2 + rng.next_int(int(2 * taxa)); i < leaves; ++i)
                active.push_back(gene.add_leaf(Id(rng.next_int(int(taxa)))));
            while (active.size() > 1) {
                const size_t width = active.size() > 2 && rng.next_int(6) == 0 ? 3 : 2;
                std::vector<Id> children;
                for (size_t k = 0; k < width; ++k) {
                    const size_t at = rng.next_int(int(active.size()));
                    children.push_back(active[at]);
                    active.erase(active.begin() + at);
                }
                active.push_back(gene.add_internal(children, rng.next_int(3) ? SPECIATION : DUPLICATION));
            }
            gene.root = active[0];
            gene.index();
            genes.push_back(std::move(gene));
        }
        for (Intersection mode : {Intersection::I1, Intersection::I2}) {
            const Observations observed = build_observations(genes, mode);
            const ColourIndex index(observed, taxa);
            GreedyTree tree(taxa);
            std::vector<Id> active;
            for (Id x = 0; x < taxa; ++x)
                active.push_back(tree.leaf(x));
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
            ColourState<uint16_t> reference(index);
            SharedColourState<uint16_t> split(index, 4, 0);
            SharedColourState<uint32_t> serial(index, 8);
            std::vector<Id> internal;
            for (Id id : tree.postorder)
                if (!tree.nodes[id].leaf())
                    internal.push_back(id);
            for (int step = 0; step < 200; ++step) {
                // Disjoint groups: two children of a node and another subtree.
                const Id v = internal[rng.next_int(int(internal.size()))];
                const Id a = tree.nodes[v].left, b = tree.nodes[v].right;
                Id c = tree.nodes[v].parent == none ? none
                     : tree.nodes[tree.nodes[v].parent].left == v ? tree.nodes[tree.nodes[v].parent].right
                                                                  : tree.nodes[tree.nodes[v].parent].left;
                if (c == none)
                    continue;
                const bool swap = rng.next_int(2);
                const Id x = swap ? b : a, y = swap ? a : b;
                const GroupScores expected = reference.groups(tree, x, y, c);
                assert(split.groups(tree, x, y, c) == expected);
                assert(serial.groups(tree, x, y, c) == expected);
                assert(split.groups(tree, c, x, y) == reference.groups(tree, c, x, y));
            }
        }
    }
}

// More species than one prefix span (4096), many of them missing from some
// families: chunked colour indexes give the single-chunk arrays.
void check_wide_colour_index() {
    JavaRandom rng(97531);
    const size_t taxa = 5000;
    std::vector<Tree> genes;
    for (int f = 0; f < 4; ++f) {
        Tree gene;
        std::vector<Id> active;
        for (size_t leaf = 0; leaf < taxa; ++leaf)
            if (rng.next_int(4))
                active.push_back(gene.add_leaf(Id(leaf)));
        for (int copy = 0; copy < 40; ++copy)
            active.push_back(gene.add_leaf(Id(rng.next_int(int(taxa)))));
        while (active.size() > 1) {
            const size_t width = active.size() > 2 && rng.next_int(9) == 0 ? 3 : 2;
            std::vector<Id> children;
            for (size_t k = 0; k < width; ++k) {
                const size_t at = rng.next_int(int(active.size()));
                children.push_back(active[at]);
                active.erase(active.begin() + at);
            }
            active.push_back(gene.add_internal(children, rng.next_int(4) ? SPECIATION : DUPLICATION));
        }
        gene.root = active[0];
        gene.index();
        genes.push_back(std::move(gene));
    }
    const Observations observed = build_observations(genes, Intersection::I2);
    for (bool encode : {false, true}) {
        const ColourIndex one(observed, taxa, encode);
        for (int workers : {5, 16}) {
            const ColourIndex chunked(observed, taxa, encode, workers);
            assert(chunked.offsets == one.offsets && chunked.memberships == one.memberships);
            assert(chunked.bytes == one.bytes && chunked.block_first == one.block_first &&
                   chunked.block_at == one.block_at && chunked.part_of_child == one.part_of_child);
        }
    }
}

// The encoded colour index visits the same children in the same order as the
// plain one, whole lists and from every block start, and scores the same.
void check_encoded_colour_index() {
    JavaRandom rng(424242);
    for (int trial = 0; trial < 3; ++trial) {
        const size_t taxa = 12 + rng.next_int(6);
        std::vector<Tree> genes;
        for (int f = 0; f < 12; ++f) {
            Tree gene;
            std::vector<Id> active;
            for (int i = 0, leaves = 3000 + rng.next_int(3000); i < leaves; ++i)
                active.push_back(gene.add_leaf(Id(rng.next_int(int(taxa)))));
            while (active.size() > 1) {
                const size_t width = active.size() > 2 && rng.next_int(9) == 0 ? 3 : 2;
                std::vector<Id> children;
                for (size_t k = 0; k < width; ++k) {
                    const size_t at = rng.next_int(int(active.size()));
                    children.push_back(active[at]);
                    active.erase(active.begin() + at);
                }
                active.push_back(gene.add_internal(children, rng.next_int(4) ? SPECIATION : DUPLICATION));
            }
            gene.root = active[0];
            gene.index();
            genes.push_back(std::move(gene));
        }
        for (Intersection mode : {Intersection::I1, Intersection::I2}) {
            const Observations observed = build_observations(genes, mode);
            const ColourIndex plain(observed, taxa);
            ColourIndex encoded(observed, taxa, true);
            assert(!plain.encoded && encoded.encoded && encoded.offsets == plain.offsets);
            assert(encoded.parts == plain.parts && encoded.part_of_child == plain.part_of_child);
            assert(encoded.frequency == plain.frequency && encoded.memberships.empty());
            {
                const auto bound = ColourIndex::chunk_bounds(observed, taxa, 8);
                assert(bound.size() == 9 && bound.front() == 0 &&
                       bound.back() == observed.child_sets.size());
                assert(std::is_sorted(bound.begin(), bound.end()) && bound[4] > 0 &&
                       bound[4] < bound.back());
            }
            for (int workers : {2, 3, 8, 64}) {
                // Chunked builds give the arrays of the single-chunk build,
                // also with more chunks than the work fills (empty chunks).
                const ColourIndex plain_k(observed, taxa, false, workers);
                const ColourIndex encoded_k(observed, taxa, true, workers);
                assert(plain_k.offsets == plain.offsets && plain_k.memberships == plain.memberships);
                assert(plain_k.parts == plain.parts && plain_k.part_of_child == plain.part_of_child);
                assert(plain_k.frequency == plain.frequency);
                assert(encoded_k.offsets == encoded.offsets && encoded_k.bytes == encoded.bytes);
                assert(encoded_k.block_first == encoded.block_first &&
                       encoded_k.block_at == encoded.block_at);
            }
            {
                // Independent reference from the sorted member lists; and the
                // allocation-free visit lists each set's species once.
                std::vector<std::vector<Id>> lists(taxa);
                for (Id child = 0; child < observed.child_sets.size(); ++child) {
                    const Id set = observed.child_sets[child];
                    std::vector<Id> visited;
                    observed.sets.visit_members(set, [&](Id taxon) { visited.push_back(taxon); });
                    std::sort(visited.begin(), visited.end());
                    assert(visited == observed.sets.member_ids(set));
                    for (Id taxon : visited)
                        lists[taxon].push_back(child);
                }
                for (Id taxon = 0; taxon < taxa; ++taxon) {
                    std::vector<Id> a;
                    plain.visit(taxon, [&](Id child) { a.push_back(child); });
                    assert(a == lists[taxon]);
                }
            }
            uint64_t longest = 0;
            for (Id taxon = 0; taxon < taxa; ++taxon) {
                const uint64_t begin = plain.offsets[taxon], end = plain.offsets[taxon + 1];
                longest = std::max(longest, end - begin);
                for (uint64_t from = begin; from <= end; from += ColourIndex::block) {
                    for (uint64_t to : {std::min(end, from + ColourIndex::block), end}) {
                        std::vector<Id> a, b;
                        plain.visit(taxon, from, to, [&](Id child) { a.push_back(child); });
                        encoded.visit(taxon, from, to, [&](Id child) { b.push_back(child); });
                        assert(a == b && a.size() == to - from);
                    }
                    if (from == end)
                        break;
                }
            }
            assert(longest > 2 * ColourIndex::block);
            assert(encoded.bytes_used() < plain.bytes_used());
            GreedyTree tree(taxa);
            std::vector<Id> active;
            for (Id x = 0; x < taxa; ++x)
                active.push_back(tree.leaf(x));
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
            ColourState<uint32_t> reference(plain), serial(encoded);
            SharedColourState<uint32_t> split(encoded, 4, 0);
            std::vector<Id> internal;
            for (Id id : tree.postorder)
                if (!tree.nodes[id].leaf() && tree.nodes[id].parent != none)
                    internal.push_back(id);
            for (int step = 0; step < 60; ++step) {
                const Id v = internal[rng.next_int(int(internal.size()))];
                const Id a = tree.nodes[v].left, b = tree.nodes[v].right;
                const GreedyNode &up = tree.nodes[tree.nodes[v].parent];
                const Id c = up.left == v ? up.right : up.left;
                const GroupScores expected = reference.groups(tree, a, b, c);
                assert(serial.groups(tree, a, b, c) == expected);
                assert(split.groups(tree, a, b, c) == expected);
            }
            // Placement on a backbone of all but the last few species.
            GreedyTree backbone(taxa);
            std::vector<Id> joined;
            for (Id x = 0; x + 3 < taxa; ++x)
                joined.push_back(backbone.leaf(x));
            while (joined.size() > 1) {
                const Id right = joined.back();
                joined.pop_back();
                const size_t at = rng.next_int(int(joined.size()));
                joined[at] = backbone.joint(joined[at], right);
            }
            backbone.root = joined[0];
            backbone.refresh();
            PlacementState<uint32_t> placed_plain(plain), placed_encoded(encoded);
            for (Id x = Id(taxa - 3); x < taxa; ++x)
                assert(placed_plain.evaluate(backbone, x) == placed_encoded.evaluate(backbone, x));
            assert(encoded.plain(4) == plain.memberships);
        }
    }
}

// Gene trees parsed straight into compact form rebuild the parsed trees node
// by node, and every S3 consumer reads the same from them.
void check_streamed_parse() {
    JavaRandom rng(8642);
    const size_t taxa = 140;
    Registry names;
    for (size_t i = 0; i < taxa; ++i)
        names.add("t" + std::to_string(i));
    std::string text;
    for (int f = 0; f < 9; ++f) {
        // A node is a duplication exactly when its children share a species.
        Tree gene;
        std::vector<Id> active;
        std::vector<std::vector<char>> below;
        for (int i = 0, leaves = 150 + rng.next_int(300); i < leaves; ++i) {
            const Id species = Id(rng.next_int(int(taxa)));
            active.push_back(gene.add_leaf(species));
            below.emplace_back(taxa, 0);
            below.back()[species] = 1;
        }
        while (active.size() > 1) {
            std::vector<Id> children;
            std::vector<std::vector<char>> sets;
            for (int k = 0; k < 2; ++k) {
                const size_t at = rng.next_int(int(active.size()));
                children.push_back(active[at]);
                sets.push_back(std::move(below[at]));
                active.erase(active.begin() + at);
                below.erase(below.begin() + at);
            }
            bool shared = false;
            for (size_t x = 0; x < taxa; ++x) {
                shared = shared || (sets[0][x] && sets[1][x]);
                sets[0][x] |= sets[1][x];
            }
            active.push_back(gene.add_internal(children, shared ? DUPLICATION : SPECIATION));
            below.push_back(std::move(sets[0]));
        }
        gene.root = active[0];
        gene.index();
        text += newick(gene, names, true) + "\n";
    }
    const auto path = std::filesystem::temp_directory_path() /
                      ("stelar-test-stream-" + std::to_string(::getpid()) + ".tre");
    auto write = [&](const std::string &content) {
        std::ofstream out(path);
        out << content;
    };
    write(text);
    Registry held_registry, parsed_registry;
    const std::vector<Tree> held = read_trees(path.string(), held_registry);
    CompactGenes parsed;
    // Windows of trees parsed in parallel register the species in the same order.
    for (int threads : {3, 8, 1}) {
        parsed_registry = Registry{};
        assert(read_compact_genes(path.string(), parsed_registry, parsed, threads));
        assert(parsed_registry.names == held_registry.names && parsed.size() == held.size());
        for (size_t t = 0; t < held.size(); ++t) {
            Tree rebuilt;
            parsed.tree(t, rebuilt);
            const Tree &x = held[t];
            assert(rebuilt.root == x.root && rebuilt.leaves == x.leaves && !rebuilt.scoped &&
                   rebuilt.missing.empty() && rebuilt.nodes.size() == x.nodes.size());
            for (size_t i = 0; i < x.nodes.size(); ++i) {
                const Node &a = rebuilt.nodes[i], &b = x.nodes[i];
                assert(a.parent == b.parent && a.child == b.child && a.next == b.next &&
                       a.taxon == b.taxon && a.lo == b.lo && a.hi == b.hi && a.event == b.event);
            }
        }
    }
    const CompactGeneTrees source(parsed);
    Config cfg;
    cfg.quiet = true;
    cfg.compute = Config::CPU;
    cfg.threads = 4;
    cfg.rounds = 2;
    for (Intersection mode : {Intersection::I1, Intersection::I2}) {
        const Observations a = build_observations(held, mode, 4);
        const Observations b = build_observations(source, mode, 4);
        assert(a.child_sets == b.child_sets && a.partitions.size() == b.partitions.size() &&
               a.sets.records.size() == b.sets.records.size());
        for (size_t p = 0; p < a.partitions.size(); ++p)
            assert(a.partitions[p].offset == b.partitions[p].offset &&
                   a.partitions[p].children == b.partitions[p].children &&
                   a.partitions[p].frequency == b.partitions[p].frequency);
        for (Id set = 0; set < a.sets.records.size(); ++set)
            assert(a.sets.member_ids(set) == b.sets.member_ids(set));
    }
    const CompactComponents x = compact_disco(held, taxa, Scope::DUPLICATION, "test", cfg);
    const CompactComponents y =
        compact_disco(source, parsed.leaves, taxa, Scope::DUPLICATION, "test", cfg);
    assert(x.leaf_off == y.leaf_off && x.taxa == y.taxa && x.shape == y.shape &&
           x.scope_tree == y.scope_tree && x.scope_lo == y.scope_lo && x.scope_hi == y.scope_hi);
    DenseForest dx, dy;
    assert(make_dense_forest(held, taxa, 4, dx) && make_dense_forest(source, taxa, 4, dy));
    assert(dx.offsets == dy.offsets && dx.species == dy.species && dx.gaps == dy.gaps);
    assert(dx.species.owned() && dy.species.owned());
    // The forest shares the species in leaf order when they are the same.
    DenseForest dz;
    const std::shared_ptr<const std::vector<Id>> leaf_species(parsed.leaves, &parsed.leaves->species);
    assert(make_dense_forest(source, taxa, 4, dz, &parsed.leaves->offsets, leaf_species));
    assert(!dz.species.owned() && dz.species.data() == parsed.leaves->species.data());
    assert(dz.offsets == dx.offsets && dz.species == dx.species && dz.gaps == dx.gaps);
    assert(dz.bytes() + 4 * dx.species.size() == dx.bytes());
    std::vector<uint64_t> shifted = parsed.leaves->offsets;
    shifted.back() += 1;
    DenseForest dw;
    assert(make_dense_forest(source, taxa, 4, dw, &shifted, leaf_species) && dw.species.owned());
    for (Intersection mode : {Intersection::I1, Intersection::I2}) {
        cfg.intersection = mode;
        const auto expected = generate_s6(held, held_registry, cfg);
        CompactGenes copy;
        assert(read_compact_genes(path.string(), parsed_registry = Registry{}, copy));
        const auto streamed = generate_s6(std::move(copy), parsed_registry, cfg);
        assert(expected.size() == streamed.size());
        for (size_t r = 0; r < expected.size(); ++r)
            assert(newick(expected[r], held_registry) == newick(streamed[r], parsed_registry));
    }
    // read_trees_parallel gives read_trees' trees, node for node, and its
    // species identifiers, also with polytomies, quoted names, comments and
    // an unterminated last tree.
    auto same_trees = [](const std::vector<Tree> &a, const std::vector<Tree> &b) {
        if (a.size() != b.size())
            return false;
        for (size_t t = 0; t < a.size(); ++t) {
            const Tree &x = a[t], &y = b[t];
            if (x.root != y.root || x.leaves != y.leaves || x.nodes.size() != y.nodes.size() ||
                x.scoped != y.scoped || x.missing != y.missing)
                return false;
            for (size_t i = 0; i < x.nodes.size(); ++i) {
                const Node &u = x.nodes[i], &v = y.nodes[i];
                if (u.parent != v.parent || u.child != v.child || u.next != v.next ||
                    u.taxon != v.taxon || u.lo != v.lo || u.hi != v.hi || u.event != v.event)
                    return false;
            }
        }
        return true;
    };
    for (const std::string &content :
         {text, text + "((t1,t2,t3),t4);\n('t 5',[c;]t2,(t9,t1)D);\n((t7,t3),t8)"}) {
        write(content);
        Registry serial_registry;
        const std::vector<Tree> serial = read_trees(path.string(), serial_registry);
        for (int threads : {1, 3, 8, 64}) {
            Registry registry;
            const std::vector<Tree> trees = read_trees_parallel(path.string(), registry, threads);
            assert(registry.names == serial_registry.names && same_trees(trees, serial));
        }
    }
    write("");
    try {
        Registry fresh;
        read_trees_parallel(path.string(), fresh, 4);
        assert(false);
    } catch (const std::invalid_argument &error) {
        assert(std::string(error.what()) == "Empty gene tree file");
    }
    // A polytomy anywhere: no compact form, nothing kept.
    write(text + "((t1,t2,t3),t4);\n");
    Registry other;
    assert(!read_compact_genes(path.string(), other, parsed) && parsed.size() == 0);
    assert(!read_compact_genes(path.string(), other = Registry{}, parsed, 4) && parsed.size() == 0);
    // Trees parsed in parallel still fail in file order: a polytomy before a
    // malformed tree gives no compact form, and of two malformed trees the
    // first one's error is reported.
    write("((t1,t2),t3);(t1,t2,t3);(t4,);\n");
    assert(!read_compact_genes(path.string(), other = Registry{}, parsed, 4) && parsed.size() == 0);
    write("((t1,t2),t3);(t1,);t2);(t3,t4));\n");
    auto error_of = [&](int threads) {
        try {
            Registry fresh;
            read_compact_genes(path.string(), fresh, parsed, threads);
        } catch (const std::exception &error) {
            return std::string(error.what());
        }
        return std::string("no error");
    };
    assert(error_of(1) != "no error" && error_of(4) == error_of(1) && error_of(2) == error_of(1));
    auto read_error = [&](int threads) {
        try {
            Registry fresh;
            if (threads)
                read_trees_parallel(path.string(), fresh, threads);
            else
                read_trees(path.string(), fresh);
        } catch (const std::exception &error) {
            return std::string(error.what());
        }
        return std::string("no error");
    };
    assert(read_error(0) == error_of(1) && read_error(4) == read_error(0) &&
           read_error(1) == read_error(0));
    std::filesystem::remove(path);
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

// The NNI refinement as first written: a full refresh and a rescan from the
// first postorder node before every move, six invalidated choices per move,
// and the per-evaluation colour state.
void reference_nni(GreedyTree &tree, const ColourIndex &index) {
    const int limit = nni_move_limit(index.taxa);
    ColourState<uint32_t> scorer(index);
    std::vector<int> cache(tree.nodes.size(), INT_MIN);
    for (int move = 0; move < limit; ++move) {
        tree.refresh();
        Id parent = none;
        int choice = 0;
        for (Id node : tree.postorder) {
            if (cache[node] == INT_MIN)
                cache[node] = nni_choice(tree, node, scorer);
            if (cache[node]) {
                parent = node;
                choice = cache[node];
                break;
            }
        }
        if (parent == none)
            break;
        GreedyNode &p = tree.nodes[parent];
        bool first = choice <= 2;
        Id child = first ? p.left : p.right;
        Id sibling = first ? p.right : p.left;
        Id a = tree.nodes[child].left, b = tree.nodes[child].right;
        Id grandparent = p.parent;
        Id moved = (choice & 1) ? b : a, kept = (choice & 1) ? a : b;
        tree.nodes[child].left = kept;
        tree.nodes[child].right = sibling;
        tree.nodes[kept].parent = tree.nodes[sibling].parent = child;
        if (first)
            p.right = moved;
        else
            p.left = moved;
        tree.nodes[moved].parent = parent;
        for (Id changed : {grandparent, parent, child, sibling, a, b})
            if (changed != none)
                cache[changed] = INT_MIN;
    }
    tree.refresh();
}

// refine_nni (subtree refresh, resumed scan, three invalidated choices,
// shared colour state over changed species only) makes the same moves as the
// reference on random multi-copy families and random guide trees, with one
// and several workers, and leaves the same layout as a full refresh.
void check_nni_against_reference() {
    JavaRandom rng(90210);
    size_t moves = 0;
    for (int trial = 0; trial < 10; ++trial) {
        const size_t taxa = 100 + rng.next_int(300);
        std::vector<Tree> genes;
        for (int f = 0, families = 2 + rng.next_int(10); f < families; ++f) {
            Tree gene;
            std::vector<Id> active;
            for (int i = 0, leaves = int(taxa / 2) + rng.next_int(int(taxa)); i < leaves; ++i)
                active.push_back(gene.add_leaf(Id(rng.next_int(int(taxa)))));
            while (active.size() > 1) {
                const size_t width = active.size() > 2 && rng.next_int(6) == 0 ? 3 : 2;
                std::vector<Id> children;
                for (size_t k = 0; k < width; ++k) {
                    const size_t at = rng.next_int(int(active.size()));
                    children.push_back(active[at]);
                    active.erase(active.begin() + at);
                }
                active.push_back(gene.add_internal(children, rng.next_int(3) ? SPECIATION : DUPLICATION));
            }
            gene.root = active[0];
            gene.index();
            genes.push_back(std::move(gene));
        }
        const Observations observed = build_observations(genes, trial % 2 ? Intersection::I2 : Intersection::I1);
        const ColourIndex index(observed, taxa, trial % 3 == 0);
        GreedyTree guide(taxa);
        {
            std::vector<Id> active;
            for (Id x = 0; x < taxa; ++x)
                active.push_back(guide.leaf(x));
            while (active.size() > 1) {
                // Mostly local joins, so that the guide is deep and uneven.
                const size_t a = rng.next_int(4) ? active.size() - 1 : rng.next_int(int(active.size()));
                const Id left = active[a];
                active.erase(active.begin() + a);
                const size_t b = rng.next_int(int(active.size()));
                const Id right = active[b];
                active.erase(active.begin() + b);
                active.push_back(guide.joint(left, right));
            }
            guide.root = active[0];
            guide.refresh();
        }
        GreedyTree expected = guide;
        reference_nni(expected, index);
        for (int threads : {1, 4}) {
            GreedyTree tree = guide;
            Config cfg;
            cfg.quiet = true;
            cfg.threads = threads;
            refine_nni(tree, index, cfg);
            for (size_t id = 0; id < tree.nodes.size(); ++id) {
                const GreedyNode &x = tree.nodes[id], &y = expected.nodes[id];
                assert(x.left == y.left && x.right == y.right && x.parent == y.parent);
                assert(x.lo == y.lo && x.hi == y.hi);
            }
            assert(tree.leaves == expected.leaves && tree.postorder == expected.postorder &&
                   tree.preorder == expected.preorder);
        }
        for (size_t id = 0; id < guide.nodes.size(); ++id) {
            const GreedyNode &x = guide.nodes[id], &y = expected.nodes[id];
            moves += x.left != y.left || x.right != y.right;
        }
        // Random rotations: the subtree layout equals a full refresh.
        GreedyTree tree = guide;
        std::vector<Id> internal;
        for (Id id : tree.postorder)
            if (!tree.nodes[id].leaf())
                internal.push_back(id);
        for (int step = 0; step < 300; ++step) {
            const Id parent = internal[rng.next_int(int(internal.size()))];
            GreedyNode &p = tree.nodes[parent];
            const bool first = rng.next_int(2);
            const Id child = first ? p.left : p.right, sibling = first ? p.right : p.left;
            if (tree.nodes[child].leaf())
                continue;
            const bool swap = rng.next_int(2);
            const Id a = tree.nodes[child].left, b = tree.nodes[child].right;
            const Id moved = swap ? b : a, kept = swap ? a : b;
            tree.nodes[child].left = kept;
            tree.nodes[child].right = sibling;
            tree.nodes[kept].parent = tree.nodes[sibling].parent = child;
            (first ? p.right : p.left) = moved;
            tree.nodes[moved].parent = parent;
            tree.refresh_subtree(parent);
            GreedyTree full = tree;
            full.refresh();
            assert(tree.leaves == full.leaves && tree.postorder == full.postorder &&
                   tree.preorder == full.preorder && tree.post_at == full.post_at &&
                   tree.pre_at == full.pre_at);
            for (size_t id = 0; id < tree.nodes.size(); ++id)
                assert(tree.nodes[id].lo == full.nodes[id].lo && tree.nodes[id].hi == full.nodes[id].hi);
            assert(tree.post_begin(parent) + 2 * (p.hi - p.lo) - 2 == tree.post_at[parent]);
        }
    }
    assert(moves > 100);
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
    // Budget 0 is the default (a share of available memory). 1 byte makes
    // every group wait until it runs alone; 64*16*2 admits two 4-leaf groups.
    for (size_t budget : {size_t(0), size_t(1), size_t(64 * 16 * 2)})
        for (int threads : {1, 4, 8}) {
            cfg.threads = threads;
            auto sources = matrices;
            GreedyTree actual = initial;
            assert(attach_partition_groups(actual, groups, edges, sources, cfg, budget) == 4);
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

// Many groups of mixed sizes: admission by charge (largest first, several
// waiting) must give node-identical trees to the serial build.
std::string balanced(Id first, Id end);
void check_admitted_group_trees() {
    std::mt19937 random(20261220);
    const size_t taxa = 600;
    Registry registry;
    for (size_t t = 0; t < taxa; ++t)
        registry.add("s" + std::to_string(t));
    std::vector<Id> identity(taxa);
    std::iota(identity.begin(), identity.end(), 0);
    GreedyTree initial(taxa);
    initial.import(parse_newick(balanced(0, 40), registry), identity);
    const auto edges = initial.preorder;
    std::vector<std::vector<Id>> groups(edges.size());
    Id next = 40;
    for (size_t i = 0; i < groups.size() && next < taxa; ++i) {
        if (random() % 4 == 0)
            continue;
        const size_t size = std::min<size_t>(taxa - next, 1 + random() % (i % 5 == 0 ? 90 : 12));
        for (size_t k = 0; k < size; ++k)
            groups[i].push_back(next++);
    }
    std::vector<Matrix> matrices;
    for (const auto &group : groups) {
        matrices.emplace_back(group.size() >= 3 ? group.size() : 0);
        for (size_t a = 0; a < matrices.back().n; ++a)
            for (size_t b = 0; b < a; ++b)
                matrices.back().set(a, b, double(random() % 7));
    }
    GreedyTree expected = initial;
    size_t nonempty = 0, largest = 0;
    for (size_t i = 0; i < groups.size(); ++i)
        if (!groups[i].empty()) {
            ++nonempty;
            largest = std::max(largest, groups[i].size());
            attach_partition(expected, edges[i], group_upgma(expected, groups[i], matrices[i]));
        }
    expected.refresh();
    Config cfg;
    cfg.quiet = true;
    for (size_t budget : {size_t(0), size_t(1), 64 * largest * largest, 64 * largest * largest / 3})
        for (int threads : {1, 3, 8}) {
            cfg.threads = threads;
            auto sources = matrices;
            GreedyTree actual = initial;
            assert(attach_partition_groups(actual, groups, edges, sources, cfg, budget) == nonempty);
            actual.refresh();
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
    // the rvalue entry releases a copy of the trees after setup
    auto released = generate_s6(std::vector<Tree>(genes), registry, parallel, &observed);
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
        assert(newick(one[round], registry) == newick(released[round], registry));
    }
    assert(newick(genes.front(), registry, true) == original);
    Config cross = serial;
    cross.rounds = 1;
    cross.cross_tree = true;
    auto recombined = generate_s6(genes, registry, cross);
    assert(recombined.size() == 1 && recombined[0].leaves.size() == registry.size());
}
} // namespace

// species below node v (test helper)
std::vector<Id> subtree_species(const Tree &t, Id v) {
    std::vector<Id> out, stack{v};
    while (!stack.empty()) {
        Id u = stack.back();
        stack.pop_back();
        if (t.nodes[u].child == none)
            out.push_back(t.nodes[u].taxon);
        for (Id c = t.nodes[u].child; c != none; c = t.nodes[c].next)
            stack.push_back(c);
    }
    return out;
}
size_t compact_trials = 0;

// Compact DISCO components against decompose's trees: every component, its
// missing species, the restriction to random backbones, the backbone
// candidates and the partition matrices.
void check_compact_components() {
    JavaRandom rng(90210);
    for (int trial = 0; trial < 40; ++trial) {
        const size_t taxa = 6 + rng.next_int(40);
        std::vector<Tree> genes;
        for (int f = 0, families = 1 + rng.next_int(10); f < families; ++f) {
            Tree gene;
            std::vector<Id> active;
            for (int i = 0, leaves = 4 + rng.next_int(int(3 * taxa)); i < leaves; ++i)
                active.push_back(gene.add_leaf(Id(rng.next_int(int(taxa)))));
            while (active.size() > 1) {
                std::vector<Id> children;
                for (size_t k = 0; k < 2; ++k) {
                    const size_t at = rng.next_int(int(active.size()));
                    children.push_back(active[at]);
                    active.erase(active.begin() + at);
                }
                // a duplication wherever the two sides share a species (as
                // tagging finds them), and now and then where they do not
                std::set<Id> a, b;
                for (Id leaf : subtree_species(gene, children[0]))
                    a.insert(leaf);
                for (Id leaf : subtree_species(gene, children[1]))
                    b.insert(leaf);
                bool shared = false;
                for (Id x : a)
                    shared = shared || b.count(x);
                active.push_back(gene.add_internal(
                    children, shared || rng.next_int(8) == 0 ? DUPLICATION : SPECIATION));
            }
            gene.root = active[0];
            gene.index();
            genes.push_back(std::move(gene));
        }
        ++compact_trials;
        Config cfg;
        cfg.quiet = true;
        cfg.compute = Config::CPU;
        cfg.threads = 1 + trial % 6;
        const DiscoResult d = decompose(genes, taxa, Scope::DUPLICATION, cfg);
        const CompactComponents c = compact_disco(genes, taxa, Scope::DUPLICATION, "test", cfg);
        assert(c.size() == d.trees.size());
        CompactGenes compact_genes;
        assert(CompactGenes::build(genes, c.positions, compact_genes) &&
               compact_genes.size() == genes.size());
        std::vector<Id> all(taxa);
        std::iota(all.begin(), all.end(), 0);
        std::vector<int> identity(taxa);
        std::iota(identity.begin(), identity.end(), 0);
        Tree rebuilt;
        for (size_t k = 0; k < c.size(); ++k) {
            const Tree &t = d.trees[k];
            c.tree(k, rebuilt);
            assert(rebuilt.leaves == t.leaves && rebuilt.nodes.size() == t.nodes.size() &&
                   rebuilt.root == t.root && rebuilt.scoped == t.scoped);
            for (size_t i = 0; i < t.nodes.size(); ++i) {
                const Node &x = rebuilt.nodes[i], &y = t.nodes[i];
                assert(x.parent == y.parent && x.child == y.child && x.next == y.next &&
                       x.taxon == y.taxon && x.lo == y.lo && x.hi == y.hi && x.event == y.event);
            }
            Bits missing;
            c.missing(k, all, identity, missing);
            assert(members(missing) == members(t.missing));
        }
        for (int backbone = 0; backbone < 4; ++backbone) {
            std::vector<Id> selected = all;
            rng.shuffle(selected);
            selected.resize(3 + rng.next_int(int(taxa - 2)));
            std::vector<int> map(taxa, -1);
            for (Id i = 0; i < selected.size(); ++i)
                map[selected[i]] = int(i);
            for (size_t k = 0; k < c.size(); ++k) {
                Tree expected = restrict_tree(d.trees[k], map), actual;
                c.restricted(k, map, actual);
                assert(actual.root == expected.root && actual.leaves == expected.leaves &&
                       actual.nodes.size() == expected.nodes.size());
                for (size_t i = 0; i < actual.nodes.size(); ++i) {
                    const Node &x = actual.nodes[i], &y = expected.nodes[i];
                    assert(x.parent == y.parent && x.child == y.child && x.next == y.next &&
                           x.taxon == y.taxon && x.lo == y.lo && x.hi == y.hi && x.event == y.event);
                }
            }
            const auto expected_genes = restrict_genes(genes, selected, taxa, cfg.threads);
            const auto actual_genes = restrict_genes(compact_genes, selected, taxa, cfg.threads);
            assert(actual_genes.size() == expected_genes.size());
            for (size_t k = 0; k < actual_genes.size(); ++k) {
                const Tree &actual = actual_genes[k], &expected = expected_genes[k];
                assert(actual.root == expected.root && actual.leaves == expected.leaves &&
                       actual.nodes.size() == expected.nodes.size() &&
                       actual.scoped == expected.scoped && actual.missing == expected.missing);
                for (size_t i = 0; i < actual.nodes.size(); ++i) {
                    const Node &x = actual.nodes[i], &y = expected.nodes[i];
                    assert(x.parent == y.parent && x.child == y.child && x.next == y.next &&
                           x.taxon == y.taxon && x.lo == y.lo && x.hi == y.hi && x.event == y.event);
                }
            }
            for (Intersection mode : {Intersection::I1, Intersection::I2}) {
                cfg.intersection = mode;
                CandidateSpace from_trees(selected.size(), mode), from_compact(selected.size(), mode);
                backbone_guides(TreeComponents{d.trees}, selected, taxa, cfg, &from_trees);
                backbone_guides(c, selected, taxa, cfg, &from_compact);
                assert(candidate_splits(from_trees) == candidate_splits(from_compact));
                assert(from_trees.eligible == from_compact.eligible);
            }
            std::vector<std::vector<Id>> groups(1 + rng.next_int(3));
            for (Id taxon : selected)
                groups[rng.next_int(int(groups.size()))].push_back(taxon);
            const auto expected = partition_matrices(TreeComponents{d.trees}, groups, taxa, cfg);
            const auto actual = partition_matrices(c, groups, taxa, cfg);
            assert(actual.size() == expected.size());
            for (size_t g = 0; g < groups.size(); ++g)
                assert(actual[g].n == expected[g].n && actual[g].values == expected[g].values);
        }
    }
}

int main() {
    for (auto [n, expected] : std::vector<std::pair<size_t, int>>{
             {1, 20}, {99, 85}, {100, 86}, {101, 86}, {200, 128},
             {201, 128}, {2000, 510}, {2001, 510}, {1000000, 19951}})
        assert(nni_move_limit(n) == expected);
    Config workers;
    workers.threads = 32;
    assert(nni_worker_count(99, workers) == 1);
    assert(nni_worker_count(100, workers) == 32);
    workers.threads = 7;
    assert(nni_worker_count(2000, workers) == 7);
    Config gpu_budget;
    assert(gpu_budget.gpu_treewalk_cap_mb == 0);
    assert(gpu_budget.gpu_occupancy == .75);
    check_deltas_and_colours();
    check_group_matrices();
    check_parallel_group_matrices();
    check_shared_colour_state();
    check_nni_against_reference();
    check_encoded_colour_index();
    check_wide_colour_index();
    check_streamed_parse();
    check_completion_streaming();
    check_compact_components();
    assert(compact_trials == 40);
    {
        Registry registry;
        std::vector<Tree> genes{parse_newick("((a,b)S,(a,c,d)S)D;", registry)};
        CompactGenes compact_genes;
        assert(!CompactGenes::build(genes, LeafSpecies::of(genes), compact_genes));
        genes = {parse_newick("((a,b)S,((a,c)S,d)S)D;", registry)};
        assert(CompactGenes::build(genes, LeafSpecies::of(genes), compact_genes));
    }
    check_parallel_group_trees();
    check_admitted_group_trees();
    check_full_path(Intersection::I1);
    check_full_path(Intersection::I2);
    std::cout << "S3 tests passed: insertion deltas, multicopy/polytomy colour scores (serial and shared state), "
                 "one-pass and parallel group matrices, completion-join admission, bounded streaming, "
                 "parallel group UPGMA, compact DISCO components and gene trees, encoded colour index, streamed compact parse, observation reuse, >100-species rounds and thread determinism\n";
}
