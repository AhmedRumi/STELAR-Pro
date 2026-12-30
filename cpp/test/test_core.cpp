#include "stelar/core.hpp"
#include <iostream>
#include <numeric>
#include <random>
using namespace stelar;
static void check(bool ok, const char *message) {
    if (!ok)
        throw std::runtime_error(message);
}

static void same_tree(const Tree &a, const Tree &b) {
    check(a.root == b.root && a.leaves == b.leaves && a.missing == b.missing &&
              a.scoped == b.scoped && a.nodes.size() == b.nodes.size(),
          "parallel restriction changed tree metadata or ordering");
    for (size_t i = 0; i < a.nodes.size(); ++i) {
        const auto &x = a.nodes[i], &y = b.nodes[i];
        check(x.parent == y.parent && x.child == y.child && x.next == y.next &&
                  x.taxon == y.taxon && x.lo == y.lo && x.hi == y.hi && x.event == y.event,
              "parallel restriction changed tagged node structure");
    }
}

static void same_observations(const Observations &a, const Observations &b) {
    check(a.child_sets == b.child_sets && a.partitions.size() == b.partitions.size() &&
              a.sets.records.size() == b.sets.records.size(),
          "parallel observation preparation changed canonical IDs or partition order");
    for (size_t i = 0; i < a.partitions.size(); ++i) {
        const auto &x = a.partitions[i], &y = b.partitions[i];
        check(x.offset == y.offset && x.children == y.children && x.frequency == y.frequency,
              "parallel observation preparation changed partition multiplicity");
    }
    for (Id i = 0; i < a.sets.records.size(); ++i)
        check(a.sets.bits(i) == b.sets.bits(i) && a.sets.count(i) == b.sets.count(i) &&
                  a.sets.first_hash(i) == b.sets.first_hash(i),
              "parallel observation preparation changed canonical species sets");
    check(a.sets.indexed_trees.size() == b.sets.indexed_trees.size(),
          "parallel observation preparation changed retained source ordering");
    for (size_t i = 0; i < a.sets.indexed_trees.size(); ++i) {
        const auto &x = *a.sets.indexed_trees[i], &y = *b.sets.indexed_trees[i];
        check(x.leaves == y.leaves && x.taxa == y.taxa && x.offsets == y.offsets &&
                  x.positions == y.positions && x.previous == y.previous,
              "parallel observation preparation changed sparse occurrence indexes");
    }
    for (size_t i = 0; i < a.sets.range_records.size(); ++i) {
        const auto &x = a.sets.range_records[i], &y = b.sets.range_records[i];
        check(x.tree == y.tree && x.lo == y.lo && x.hi == y.hi && x.count == y.count &&
                  x.range_offset == y.range_offset && x.range_count == y.range_count &&
                  x.complement == y.complement,
              "parallel observation preparation changed indexed range tuples");
    }
}

static void same_candidates(CandidateSpace &a, CandidateSpace &b) {
    a.finalize();
    b.finalize();
    check(a.root == b.root && a.eligible == b.eligible && a.splits.size() == b.splits.size() &&
              a.offsets == b.offsets && a.transitions == b.transitions &&
              a.sets.records.size() == b.sets.records.size(),
          "parallel candidate preparation changed canonical IDs or transition order");
    for (Id i = 0; i < a.sets.records.size(); ++i)
        check(a.sets.bits(i) == b.sets.bits(i) && a.sets.first_hash(i) == b.sets.first_hash(i),
              "parallel candidate preparation changed canonical clades or hashes");
    for (size_t i = 0; i < a.splits.size(); ++i) {
        const auto &x = a.splits[i], &y = b.splits[i];
        check(x.parent == y.parent && x.left == y.left && x.right == y.right,
              "parallel candidate preparation changed ordered split IDs");
    }
    check(a.sets.indexed_trees.size() == b.sets.indexed_trees.size(),
          "parallel candidates changed retained source count");
    for (size_t i = 0; i < a.sets.indexed_trees.size(); ++i)
        check(a.sets.indexed_trees[i]->leaves == b.sets.indexed_trees[i]->leaves,
              "parallel candidates changed retained source order");
    for (size_t i = 0; i < a.sets.range_records.size(); ++i) {
        const auto &x = a.sets.range_records[i], &y = b.sets.range_records[i];
        check(x.tree == y.tree && x.lo == y.lo && x.hi == y.hi && x.count == y.count &&
                  x.range_offset == y.range_offset && x.range_count == y.range_count &&
                  x.complement == y.complement,
              "parallel candidates changed canonical range tuples");
    }
}

// I2 interning (parallel lookups, serial commit of new sets and partitions)
// against the unchanged bitset path: on binary multi-copy families both give
// the same set identifiers in the same order, the same species per set, and
// the same partitions with the same multiplicities, for every window size.
static void indexed_interning_matches_bitsets() {
    JavaRandom rng(7171);
    for (int trial = 0; trial < 6; ++trial) {
        const size_t taxa = 20 + rng.next_int(200);
        std::vector<Tree> genes;
        for (int f = 0, families = 20 + rng.next_int(60); f < families; ++f) {
            Tree gene;
            std::vector<Id> active;
            // Few distinct shapes, so that sets and partitions repeat across families.
            const int leaves = 2 + rng.next_int(int(taxa));
            for (int i = 0; i < leaves; ++i)
                active.push_back(gene.add_leaf(Id(rng.next_int(int(taxa)))));
            while (active.size() > 1) {
                const size_t at = rng.next_int(3) ? active.size() - 2 : rng.next_int(int(active.size() - 1));
                const Id left = active[at], right = active[at + 1];
                active.erase(active.begin() + at, active.begin() + at + 2);
                active.insert(active.begin() + at,
                              gene.add_internal({left, right}, rng.next_int(5) ? SPECIATION : DUPLICATION));
            }
            gene.root = active[0];
            gene.index();
            genes.push_back(std::move(gene));
            if (rng.next_int(3) == 0)
                genes.push_back(genes[rng.next_int(int(genes.size()))]);
        }
        const auto dense = build_observations(genes, Intersection::I1, 1);
        for (int threads : {1, 3, 8}) {
            const auto indexed = build_observations(genes, Intersection::I2, threads);
            check(indexed.child_sets == dense.child_sets &&
                      indexed.partitions.size() == dense.partitions.size() &&
                      indexed.sets.records.size() == dense.sets.records.size(),
                  "I2 interning changed set or partition identifiers");
            for (size_t i = 0; i < dense.partitions.size(); ++i) {
                const auto &x = dense.partitions[i], &y = indexed.partitions[i];
                check(x.offset == y.offset && x.children == y.children && x.frequency == y.frequency,
                      "I2 interning changed partition multiplicity");
            }
            for (Id id = 0; id < dense.sets.records.size(); ++id)
                check(indexed.sets.member_ids(id) == members(dense.sets.bits(id)),
                      "I2 interning changed a canonical species set");
        }
    }
}

// Parallel candidate insertion against serial add_tree on random trees: most
// sets and splits come again (few species, many trees), single-copy and
// multi-copy trees alternate, and some nodes are polytomies or duplications.
static void random_candidate_insertion() {
    std::mt19937 random(20261221);
    Registry registry;
    for (int t = 0; t < 24; ++t)
        registry.add("t" + std::to_string(t));
    auto random_newick = [&](bool repeated) {
        std::vector<std::string> parts;
        const size_t leaves = 2 + random() % 22;
        std::vector<int> order(24);
        std::iota(order.begin(), order.end(), 0);
        std::shuffle(order.begin(), order.end(), random);
        for (size_t i = 0; i < leaves; ++i)
            parts.push_back("t" + std::to_string(repeated && i % 3 == 2 ? order[random() % i]
                                                                       : order[i]));
        while (parts.size() > 1) {
            const size_t take = std::min<size_t>(parts.size(), random() % 5 == 0 ? 3 : 2);
            const size_t at = random() % (parts.size() - take + 1);
            std::string merged = "(";
            for (size_t k = 0; k < take; ++k)
                merged += (k ? "," : "") + parts[at + k];
            merged += random() % 4 == 0 ? ")D" : ")S";
            parts.erase(parts.begin() + at, parts.begin() + at + take);
            parts.insert(parts.begin() + at, merged);
        }
        return parts.front() + ";";
    };
    std::vector<Tree> genes;
    for (int g = 0; g < 600; ++g)
        genes.push_back(parse_newick(random_newick(g % 5 == 4), registry, true, false));
    for (bool original : {false, true}) {
        CandidateSpace expected(registry.size(), Intersection::I2);
        for (const auto &gene : genes)
            expected.add_tree(gene, original);
        for (int threads : {3, 16}) {
            CandidateSpace parallel(registry.size(), Intersection::I2);
            parallel.add_trees(genes, original, threads, 0, 250);
            parallel.add_trees(genes, original, threads, 250);
            same_candidates(expected, parallel);
        }
    }
    std::cout << "Random parallel I2 candidate insertion (600 trees, single- and multi-copy): "
                 "exact IDs, eligibility and splits PASS\n";
}

static void parallel_preparation() {
    Registry registry;
    std::vector<Tree> templates;
    for (const char *text : {"(((A,B)S,(C,D)S)S,((A,B)S,(C,D)S)S)D;",
                             "(((A,B)S,C,D)S,A)D;", "(E,F,G,H)S;", "A;",
                             "((D,C)S,(B,A)S)S;", "((A,C)S,(B,D)S)D;"})
        templates.push_back(parse_newick(text, registry, true, false));
    templates.push_back(Tree{});
    // Force multiple windows and non-uniform families, including redundant
    // canonical sources and the all-species but physically non-root polytomy.
    std::vector<Tree> genes;
    for (size_t i = 0; i < 83; ++i)
        genes.push_back(templates[(i * 11 + i / 7) % templates.size()]);
    genes[0].scoped = true;
    genes[0].missing = set_union(singleton(registry.find("E")), singleton(129));
    const auto originals = genes;
    std::vector<Id> selected{registry.find("D"), registry.find("A"), registry.find("G")};
    const auto serial = restrict_genes(genes, selected, 130, 1);
    for (int threads : {4, 7, 4}) {
        auto restricted = restrict_genes(genes, selected, 130, threads);
        check(restricted.size() == serial.size(), "parallel restriction filtered different genes");
        for (size_t i = 0; i < restricted.size(); ++i)
            same_tree(serial[i], restricted[i]);
    }
    check(!serial.empty() && std::any_of(serial.begin(), serial.end(), [](const Tree &tree) {
              return tree.leaves.size() == 1;
          }), "restriction must retain original one-leaf filtering behavior");
    for (Intersection mode : {Intersection::I1, Intersection::I2}) {
        auto expected = build_observations(genes, mode, 1);
        for (int threads : {4, 7, 4})
            same_observations(expected, build_observations(genes, mode, threads));
        check(build_observations(std::vector<Tree>{}, mode, 4).partitions.empty(),
              "empty parallel observation preparation");
        auto physical = build_observations({templates[1]}, mode, 4);
        check(physical.partitions.size() == (mode == Intersection::I2 ? 2U : 1U),
              "physical outside-copy polytomy semantics changed");
        for (bool original : {false, true}) {
            CandidateSpace expected_candidates(registry.size(), mode);
            for (const auto &gene : genes)
                expected_candidates.add_tree(gene, original);
            for (int threads : {1, 4, 7, 16, 64, 4}) {
                CandidateSpace parallel(registry.size(), mode);
                parallel.add_trees(genes, original, threads, 0, 37);
                parallel.add_trees(genes, original, threads, 37);
                same_candidates(expected_candidates, parallel);
            }
            CandidateSpace expected_window(registry.size(), mode), actual_window(registry.size(), mode);
            for (size_t i = 11; i < 42; ++i)
                expected_window.add_tree(genes[i], original);
            actual_window.add_trees(genes, original, 4, 11, 42);
            same_candidates(expected_window, actual_window);
        }
    }
    for (size_t i = 0; i < genes.size(); ++i)
        same_tree(genes[i], originals[i]);
    check(restrict_genes({}, selected, 130, 4).empty(), "empty parallel restriction");
    check(restrict_genes(genes, {}, 130, 4).empty(), "restriction to no species");
    std::cout << "Bounded parallel gene restriction and I1/I2 preparation: exact IDs, "
                 "source order, duplicate frequencies and physical polytomies PASS\n";
}

static void frozen_scoring() {
    Registry registry;
    Tree first = parse_newick("((A,B)S,(C,D)S)S;", registry, true, false);
    Tree second = parse_newick("((A,C)S,(B,D)S)S;", registry, true, false);
    Tree gene = parse_newick("(((A,B)S,(C,D)S)S,((A,B)S,(C,D)S)S)D;",
                             registry, true, false);
    Config cfg;
    cfg.compute = Config::CPU;
    cfg.threads = 4;
    cfg.quiet = true;
    for (Intersection mode : {Intersection::I1, Intersection::I2}) {
        CandidateSpace candidates(registry.size(), mode);
        candidates.add_tree(first);
        candidates.add_tree(second);
        candidates.add_cross(cfg);
        auto observed = build_observations({gene}, mode, 4);
        const auto before = infer(candidates, observed, registry, cfg);
        std::vector<Score> weights;
        for (const auto &split : candidates.splits)
            weights.push_back(split_weight(candidates.sets, split.left, split.right, observed));
        const Id focus_taxon = registry.find("D");
        const std::vector<Id> selected{registry.find("A"), registry.find("B"), registry.find("C")};
        const auto focus = cpu_focus(observed, registry.size(), focus_taxon, selected);
        candidates.freeze();
        observed.sets.freeze();
        candidates.freeze();
        observed.sets.freeze();
        check(candidates.sets.frozen() && observed.sets.frozen() &&
                  candidates.sets.fingerprints.capacity() == 0 &&
                  observed.sets.fingerprints.capacity() == 0,
              "freeze must be idempotent and release construction fingerprints");
        const auto after = infer(candidates, observed, registry, cfg);
        check(before.score == after.score && before.scored == after.scored &&
                  newick(before.tree, registry) == newick(after.tree, registry),
              "freeing construction tables changed inference");
        for (size_t i = 0; i < candidates.splits.size(); ++i) {
            const auto &split = candidates.splits[i];
            check(weights[i] == split_weight(candidates.sets, split.left, split.right, observed),
                  "freeing construction tables changed exact weight");
        }
        const auto after_focus = cpu_focus(observed, registry.size(), focus_taxon, selected);
        check(focus.pair == after_focus.pair && focus.sister == after_focus.sister,
              "freeing construction tables changed focused query");
        auto reject = [](const std::function<void()> &function) {
            bool caught = false;
            try { function(); } catch (const std::logic_error &) { caught = true; }
            check(caught, "frozen pool must reject construction APIs explicitly");
        };
        reject([&] { candidates.sets.intern(singleton(0)); });
        reject([&] { candidates.sets.find(singleton(0)); });
        reject([&] { candidates.sets.find_difference(candidates.root, 0); });
        reject([&] { candidates.sets.first_hash(0); });
        reject([&] { candidates.add_cluster(singleton(0)); });
        reject([&] { candidates.add_tree(first); });
        reject([&] { candidates.add_trees({first}, false, 4); });
        reject([&] { candidates.add_cross(cfg); });
        reject([&] { candidates.add_split(candidates.root, 0, 1); });
        if (mode == Intersection::I2) {
            auto source = std::make_shared<IndexedTree>(std::vector<Id>{0, 1});
            auto hash = indexed_fingerprint({0, 1});
            reject([&] { candidates.sets.intern_range(source, 0, 2, false, hash); });
            reject([&] { candidates.sets.intern_ranges(source, {{0, 2}}, false, hash); });
        }
    }
    std::cout << "Construction table disposal: frozen CPU weights/focus/inference parity "
                 "and mutation rejection for I1/I2 PASS\n";
}

static uint64_t brute(const Bits &a, const Bits &b, const std::vector<Bits> &children) {
    uint64_t result = 0;
    for (size_t sister = 0; sister < children.size(); ++sister) {
        const auto x = members(children[sister]);
        for (size_t outside = 0; outside < children.size(); ++outside)
            if (outside != sister)
                for (Id z : members(children[outside]))
                    for (size_t i = 0; i < x.size(); ++i)
                        for (size_t j = i + 1; j < x.size(); ++j)
                            result += (contains(a, x[i]) && contains(a, x[j]) && contains(b, z)) ||
                                      (contains(b, x[i]) && contains(b, x[j]) && contains(a, z));
    }
    return result;
}

int main() {
    try {
        Registry quoted;
        auto parsed = parse_newick("[outer[nested]](('a b':.2,'it''s':.4)S,C)D;", quoted);
        check(quoted.size() == 3 && quoted.find("a b") != none && quoted.find("it's") != none,
              "quoted label or nested comment parsing");
        check(parsed.nodes[parsed.root].event == DUPLICATION,
              "root event tag must survive parsing");
        Registry roundtrip;
        check(parse_newick(newick(parsed, quoted, true), roundtrip).leaves.size() == 3,
              "quoted label round trip");
        bool rejected = false;
        try {
            parse_newick("((A,B),C;", quoted);
        } catch (const std::invalid_argument &) {
            rejected = true;
        }
        check(rejected, "malformed Newick must be rejected");
        indexed_interning_matches_bitsets();
        std::atomic<size_t> tasks{0};
        for (int threads : {4, 2, 1, 4})
            parallel_for(23, threads,
                         [&](size_t) { parallel_for(7, 4, [&](size_t) { ++tasks; }); });
        check(tasks == 4 * 23 * 7, "persistent pool reconfiguration/nested tasks");
        rejected = false;
        try {
            parallel_for(10, 3, [](size_t i) {
                if (i == 3)
                    throw std::invalid_argument("intentional worker exception");
            });
        } catch (const std::invalid_argument &) {
            rejected = true;
        }
        check(rejected, "worker exceptions must propagate without deadlocking");
        tasks = 0;
        parallel_for(19, 3, [&](size_t) { ++tasks; });
        check(tasks == 19, "pool remains usable after a failed task");
        parallel_preparation();
        random_candidate_insertion();
        frozen_scoring();
        SetPool pool;
        const Id a = pool.intern({1, 2, 0, 0});
        check(a == pool.intern({1, 2}), "set interning must trim trailing zero words");
        check(pool.count(a) == 2, "set cardinality");
        check(pool.intersect(a, pool, a) == 2, "set intersection");
        check(pool.find({1, 2, 0}) == a, "set lookup zero trimming");
        CandidateSpace space(130);
        const Id p = space.add_cluster(set_union(singleton(0), singleton(129)));
        const Id l = space.add_cluster(singleton(0)), r = space.add_cluster(singleton(129));
        space.add_split(p, l, r);
        space.add_split(p, r, l);
        space.add_split(p, l, r);
        check(space.splits.size() == 1, "unordered child split deduplication");

        std::mt19937 rng(19137);
        for (int trial = 0; trial < 80; ++trial) {
            const int n = trial % 3 == 0 ? 130 : 17, degree = trial % 4 + 2;
            Bits left, right;
            std::vector<Bits> children(degree);
            for (Id t = 0; t < Id(n); ++t) {
                if (rng() % 3 == 0)
                    left = set_union(left, singleton(t));
                else if (rng() % 2)
                    right = set_union(right, singleton(t));
                if (rng() % 5)
                    children[rng() % degree] = set_union(children[rng() % degree], Bits{});
            }
            // Distinct child species sets, including empty/unobserved species.
            for (Id t = 0; t < Id(n); ++t)
                if (rng() % 5) {
                    const auto index = rng() % degree;
                    children[index] = set_union(children[index], singleton(t));
                }
            SetPool candidates;
            const Id li = candidates.intern(left), ri = candidates.intern(right);
            Observations obs;
            obs.partitions.push_back({0, uint32_t(degree), 7});
            for (const auto &bits : children)
                obs.child_sets.push_back(obs.sets.intern(bits));
            check(split_weight(candidates, li, ri, obs) == Score(brute(left, right, children)) * 7,
                  "binary/polytomy split formula disagrees with triplet enumeration");
        }

        Registry registry;
        auto gene = parse_newick("(((A,B),(C,D)),((A,B),(C,D)))D;", registry, true, false);
        auto observations = build_observations({gene});
        check(observations.partitions.size() == 3,
              "identical observed child partitions must deduplicate");
        for (const auto &observation : observations.partitions)
            check(observation.frequency == 2, "deduplicated observation frequency");
        SetPool taxa;
        Id ab =
            taxa.intern(set_union(singleton(registry.find("A")), singleton(registry.find("B"))));
        Id cd =
            taxa.intern(set_union(singleton(registry.find("C")), singleton(registry.find("D"))));
        check(split_weight(taxa, ab, cd, observations) == 8,
              "multicopy root-event exact triplet score");

        // The active exact type must remain exact beyond unsigned 64-bit scores.
        Bits wide_a, wide_b;
        for (Id i = 0; i < 10000; ++i) {
            auto &bits = i < 5000 ? wide_a : wide_b;
            if (bits.size() <= i / 64)
                bits.resize(i / 64 + 1);
            bits[i / 64] |= uint64_t(1) << (i % 64);
        }
        SetPool wide;
        const Id wa = wide.intern(wide_a), wb = wide.intern(wide_b);
        Observations large;
        large.child_sets = {large.sets.intern(wide_a), large.sets.intern(wide_b)};
        large.partitions.push_back({0, 2, UINT32_MAX});
        const Score expected = Score(5000) * 5000 * 9998 / 2 * UINT32_MAX;
        check(expected > Score(UINT64_MAX), "128-bit test must exceed uint64 range");
        check(split_weight(wide, wa, wb, large) == expected, "128-bit exact score overflow");
        std::cout << "Core compact sets/deduplication, binary/polytomy brute triplets, multicopy "
                     "tags and uint128 PASS\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "Core test failed: " << error.what() << '\n';
        return 1;
    }
}
