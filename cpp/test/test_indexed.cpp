#include "stelar/core.hpp"
#include "stelar/compact_tiles.hpp"
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <sstream>

using namespace stelar;
namespace {
void ensure(bool ok, const std::string &what) {
    if (!ok)
        throw std::runtime_error(what);
}
std::vector<Id> unique(std::vector<Id> x) {
    std::sort(x.begin(), x.end());
    x.erase(std::unique(x.begin(), x.end()), x.end());
    return x;
}
Bits bitset_of(const std::vector<Id> &x) {
    Bits result;
    for (Id a : x) {
        if (result.size() <= a / 64)
            result.resize(a / 64 + 1);
        result[a / 64] |= uint64_t(1) << (a % 64);
    }
    return result;
}
std::vector<Id> physical_members(const IndexedTree &t, const std::vector<RangeSpan> &ranges,
                                 bool complement) {
    std::vector<Id> result;
    for (size_t p = 0; p < t.leaves.size(); ++p) {
        bool inside = false;
        for (auto range : ranges)
            inside |= range.lo <= p && p < range.hi;
        if (inside != complement)
            result.push_back(t.leaves[p]);
    }
    return unique(result);
}
uint32_t intersect_oracle(const std::vector<Id> &a, const std::vector<Id> &b) {
    size_t i = 0, j = 0;
    uint32_t count = 0;
    while (i < a.size() && j < b.size()) {
        if (a[i] < b[j])
            ++i;
        else if (b[j] < a[i])
            ++j;
        else {
            ++count;
            ++i;
            ++j;
        }
    }
    return count;
}
Id range_set(SetPool &pool, std::shared_ptr<const IndexedTree> t,
             const std::vector<RangeSpan> &ranges, bool complement = false) {
    auto expected = physical_members(*t, ranges, complement);
    Id id = ranges.size() == 1
                ? pool.intern_range(t, ranges[0].lo, ranges[0].hi, complement,
                                    indexed_fingerprint(expected))
                : pool.intern_ranges(t, ranges, complement, indexed_fingerprint(expected));
    ensure(pool.member_ids(id) == expected, "range/multirange species membership");
    ensure(pool.count(id) == expected.size(), "range distinct-species cardinality");
    return id;
}
void index_and_intersections() {
    ensure(Config{}.intersection == Intersection::I2, "Config default must be I2");
    ensure(!SetPool{}.indexed() && !CandidateSpace(2).sets.indexed() &&
               !Observations{}.sets.indexed(),
           "low-level I1 oracle compatibility constructors");
    auto sparse = std::make_shared<IndexedTree>(std::vector<Id>{1000000, 5, 1000000, 999999, 5});
    ensure(sparse->taxa.size() == 3 && sparse->offsets.size() == 4,
           "sparse index must not allocate one row per global taxon");
    ensure(sparse->positions.size() == sparse->leaves.size(), "all occurrences are indexed");
    SetPool sparse_pool(Intersection::I2);
    Id middle = range_set(sparse_pool, sparse, {{1, 3}});
    Id outside = range_set(sparse_pool, sparse, {{1, 3}}, true);
    ensure(sparse_pool.contains(middle, 1000000) && sparse_pool.contains(outside, 1000000),
           "crossing copy remains both inside and physically outside the range");
    ensure(sparse_pool.contains(outside, 5), "copy in complement must not be subtracted by species");
    ensure(sparse_pool.arena.empty(), "I2 must not retain dense bitset words");

    std::mt19937 random(0x4ac913);
    for (unsigned trial = 0; trial < 120; ++trial) {
        Id n = trial % 3 ? 17 : 201;
        std::vector<Id> x(73), y(91);
        for (Id &v : x)
            v = random() % n;
        for (Id &v : y)
            v = random() % n;
        auto tx = std::make_shared<IndexedTree>(std::move(x));
        auto ty = std::make_shared<IndexedTree>(std::move(y));
        SetPool a(Intersection::I2), b(Intersection::I2);
        std::vector<RangeSpan> rx = {{3, 11}, {21, 39}, {52, 67}};
        std::vector<RangeSpan> ry = {{0, 19}, {35, 50}, {76, 91}};
        for (bool ca : {false, true})
            for (bool cb : {false, true}) {
                Id ai = range_set(a, tx, rx, ca), bi = range_set(b, ty, ry, cb);
                auto ax = physical_members(*tx, rx, ca), by = physical_members(*ty, ry, cb);
                uint32_t expected = intersect_oracle(ax, by);
                ensure(a.intersect(ai, b, bi) == expected && b.intersect(bi, a, ai) == expected,
                       "multi-range/complement binary-search intersection");
                SetPool dense;
                Id da = dense.intern(bitset_of(ax)), db = dense.intern(bitset_of(by));
                ensure(dense.intersect(da, dense, db) == expected, "independent dense oracle");
            }
        for (uint32_t lo : {0U, 7U, 23U, 72U}) {
            uint32_t hi = std::min<uint32_t>(73, lo + 19);
            for (bool complement : {false, true}) {
                Id ai = range_set(a, tx, {{lo, hi}}, complement);
                auto ax = physical_members(*tx, {{lo, hi}}, complement);
                for (Id taxon = 0; taxon < n + 1; ++taxon) {
                    bool expected = std::binary_search(ax.begin(), ax.end(), taxon);
                    ensure(tx->contains(taxon, lo, hi, complement) == expected &&
                               a.contains(ai, taxon) == expected,
                           "all-position membership including absent species");
                }
            }
        }
        ensure(a.arena.empty() && b.arena.empty() &&
                   a.range_records.size() == a.records.size(),
               "every I2 set is a tuple, not a retained bitset");
    }
    std::cout << "I2 sparse all-copy indexes, range/complement/multirange intersections PASS\n";
}
void collisions_and_lifetimes() {
    SetPool pool(Intersection::I2);
    auto a = std::make_shared<IndexedTree>(std::vector<Id>{1, 2, 1});
    auto b = std::make_shared<IndexedTree>(std::vector<Id>{3, 4, 3});
    const auto collision = indexed_fingerprint({1, 2});
    Id first = pool.intern_range(a, 0, 3, false, collision);
    Id second = pool.intern_range(b, 0, 3, false, collision);
    ensure(first != second && pool.member_ids(first) == std::vector<Id>({1, 2}) &&
               pool.member_ids(second) == std::vector<Id>({3, 4}),
           "equal count/sum/XOR hash collision must compare exact species membership");
    size_t retained = pool.indexed_trees.size();
    auto equivalent = std::make_shared<IndexedTree>(std::vector<Id>{2, 1, 2, 1});
    std::weak_ptr<const IndexedTree> redundant = equivalent;
    ensure(pool.intern_range(equivalent, 0, 4, false, collision) == first,
           "duplicate-invariant range interning across distinct orderings");
    equivalent.reset();
    ensure(pool.indexed_trees.size() == retained && redundant.expired(),
           "duplicate clade must not retain a redundant completed-tree index");
    std::weak_ptr<const IndexedTree> owner = a;
    a.reset();
    ensure(!owner.expired() && pool.member_ids(first) == std::vector<Id>({1, 2}),
           "tuple owner survives source/completed-tree disposal");
    pool = SetPool(Intersection::I2);
    ensure(owner.expired(), "tuple indexes are released with their owning set pool");
    ensure(indexed_fingerprint({1, 2}).sums == indexed_fingerprint({2, 1, 2, 1}).sums &&
               indexed_fingerprint({1, 2}).xors == indexed_fingerprint({2, 1, 2, 1}).xors &&
               indexed_fingerprint({1, 2}).count == 2,
           "species hashing counts every species exactly once");
    std::cout << "I2 forced exact collision checks and disposed-tree tuple lifetimes PASS\n";
}
std::string set_key(const SetPool &pool, Id set) {
    std::ostringstream out;
    for (Id taxon : pool.member_ids(set))
        out << taxon << ',';
    return out.str();
}
std::map<std::vector<std::string>, uint32_t> observation_keys(const Observations &o) {
    std::map<std::vector<std::string>, uint32_t> result;
    for (const auto &p : o.partitions) {
        std::vector<std::string> key;
        for (size_t i = 0; i < p.children; ++i)
            key.push_back(set_key(o.sets, o.child_sets[p.offset + i]));
        std::sort(key.begin(), key.end());
        result[key] += p.frequency;
    }
    return result;
}
std::set<std::string> split_keys(const CandidateSpace &space) {
    std::set<std::string> result;
    for (const auto &s : space.splits) {
        std::string a = set_key(space.sets, s.left), b = set_key(space.sets, s.right);
        if (a > b)
            std::swap(a, b);
        result.insert(set_key(space.sets, s.parent) + "|" + a + "|" + b);
    }
    return result;
}
void compare_cuda(CandidateSpace &space, const Observations &o, Config cfg) {
    std::vector<Id> ids(space.splits.size());
    std::iota(ids.begin(), ids.end(), 0);
    auto actual = cuda_weights(space, o, ids, cfg);
    ensure(actual.size() == ids.size(), "I2 CUDA score result shape");
    for (size_t i = 0; i < ids.size(); ++i) {
        const auto &s = space.splits[ids[i]];
        auto expected = split_weight(space.sets, s.left, s.right, o);
        ensure(actual[i] == expected, "I2 CUDA exact score mismatch " + std::to_string(i));
    }
}
void multirange_weights(bool gpu) {
    CandidateSpace space(8, Intersection::I2);
    auto candidate = std::make_shared<IndexedTree>(std::vector<Id>{7, 3, 2, 6, 0, 4, 1, 5});
    Id left = range_set(space.sets, candidate, {{0, 2}, {5, 7}}),
       right = range_set(space.sets, candidate, {{0, 2}, {5, 7}}, true);
    space.add_split(space.root, left, right);
    left = range_set(space.sets, candidate, {{0, 4}});
    right = range_set(space.sets, candidate, {{0, 4}}, true);
    space.add_split(space.root, left, right);
    auto gene = std::make_shared<IndexedTree>(
        std::vector<Id>{0, 1, 2, 3, 0, 4, 5, 6, 7, 3, 4, 6, 7, 1, 2, 5});
    Observations o(Intersection::I2), dense;
    const std::vector<RangeSpan> ranges = {{0, 4}, {7, 9}};
    o.child_sets = {range_set(o.sets, gene, ranges), range_set(o.sets, gene, ranges, true),
                    range_set(o.sets, gene, {{0, 3}}), range_set(o.sets, gene, {{5, 8}}),
                    range_set(o.sets, gene, {{10, 15}}), range_set(o.sets, gene, {{3, 6}})};
    o.partitions = {{0, 2, 7}, {2, 3, 13}, {5, 1, 17}};
    dense.partitions = o.partitions;
    for (Id id : o.child_sets)
        dense.child_sets.push_back(dense.sets.intern(o.sets.bits(id)));
    SetPool dense_candidates;
    for (const auto &s : space.splits) {
        Id a = dense_candidates.intern(space.sets.bits(s.left)),
           b = dense_candidates.intern(space.sets.bits(s.right));
        ensure(split_weight(space.sets, s.left, s.right, o) ==
                   split_weight(dense_candidates, a, b, dense),
               "multi-range/complement score with overlapping observed copies differs from I1");
    }
    if (gpu) {
        Config cfg;
        cfg.compute = Config::GPU;
        cfg.intersection = Intersection::I2;
        cfg.gpu_strict = true;
        cfg.quiet = true;
        cfg.gpu_batch_size = 1;
        compare_cuda(space, o, cfg);
        cfg.score_type = "int128";
        compare_cuda(space, o, cfg);
    }
    ensure(o.sets.arena.empty() && space.sets.arena.empty(), "multi-range I2 retained dense masks");
    std::cout << "I2 multirange/complement candidate and observed-partition scoring PASS\n";
}
void observations_and_candidates(bool gpu) {
    Registry registry;
    for (Id t = 0; t < 201; ++t)
        registry.add("t" + std::to_string(t));
    std::vector<Tree> genes;
    for (const std::string input : {
             "(((t0,t63),(t64,t127)),(t128,(t129,t200)))S;",
             "(((t0,t63),(t64,t127)),((t0,t63),(t64,t127)))D;",
             "((t0,t64,t129),(t63,(t128,t200)))S;",
             "((t0,t63),(t0,(t64,t200)))D;"})
        genes.push_back(parse_newick(input, registry, false, false));
    genes.push_back(genes[0]);
    auto dense = build_observations(genes, Intersection::I1);
    auto indexed = build_observations(genes, Intersection::I2);
    ensure(dense.partitions.size() == indexed.partitions.size(),
           "duplicate rooted observations must occupy one canonical record");
    ensure(observation_keys(dense) == observation_keys(indexed),
           "original speciation-rooted observation multiplicity, roots and polytomies");
    ensure(indexed.sets.arena.empty(), "I2 observation pool retained a bitset");
    CandidateSpace a(registry.size(), Intersection::I1), b(registry.size(), Intersection::I2);
    for (const auto &t : genes) {
        a.add_tree(t, true);
        b.add_tree(t, true);
    }
    auto x = split_keys(a), y = split_keys(b);
    ensure(a.splits.size() == b.splits.size() && a.sets.records.size() == b.sets.records.size(),
           "duplicate candidate clades/splits must be interned and scored once");
    ensure(x == y, "candidate source admission or duplication-aware clade identity differs");
    // Destruction of every source graph must leave both observations and candidate
    // tuple memberships intact. This models streamed completion batch disposal.
    genes.clear();
    genes.shrink_to_fit();
    ensure(split_keys(b) == y, "candidate tuple dangling after source topology disposal");
    for (const auto &s : b.splits) {
        Id left = a.sets.find(b.sets.bits(s.left)), right = a.sets.find(b.sets.bits(s.right));
        ensure(left != none && right != none, "indexed candidate absent from I1 oracle");
        ensure(split_weight(b.sets, s.left, s.right, indexed) ==
                   split_weight(a.sets, left, right, dense),
               "I2 indexed triplet score differs from I1 on original genes");
    }
    Config cfg;
    cfg.quiet = true;
    cfg.threads = 4;
    cfg.intersection = Intersection::I2;
    cfg.compute = gpu ? Config::GPU : Config::CPU;
    cfg.gpu_strict = true;
    if (gpu) {
        cfg.gpu_batch_size = 1;
        compare_cuda(b, indexed, cfg);
        cfg.gpu_batch_size = 0;
        cfg.gpu_batches = 3;
        compare_cuda(b, indexed, cfg);
        cfg.gpu_batches = 0;
        cfg.no_gpu_batch = true;
        cfg.score_type = "int128";
        compare_cuda(b, indexed, cfg);
    }
    auto device = gpu ? make_cuda_focus(indexed, registry.size(), cfg) : nullptr;
    if (gpu)
        ensure(bool(device), "I2 CUDA focus unavailable");
    for (Id focus : {Id(0), Id(1), Id(64), Id(128), Id(200)}) {
        std::vector<Id> selected = {200, 129, 128, 127, 64, 63, 0};
        selected.erase(std::remove(selected.begin(), selected.end(), focus), selected.end());
        for (int pass = 0; pass < 3; ++pass) {
            if (pass == 2)
                selected.resize(3);
            auto expected = cpu_focus(dense, registry.size(), focus, selected);
            auto actual = cpu_focus(indexed, registry.size(), focus, selected);
            ensure(expected.pair == actual.pair && expected.sister == actual.sister,
                   "I2 CPU focused slice differs from I1");
            if (gpu) {
                auto cuda = device->focus(focus, selected);
                ensure(expected.pair == cuda.pair && expected.sister == cuda.sister,
                       "I2 CUDA focused unsorted slice/cache replacement differs from CPU");
            }
        }
    }
    if (gpu) {
        auto empty = device->focus(1, {});
        ensure(empty.pair.empty() && empty.sister.empty(), "empty selected focused slice");
    }
    std::cout << "I2 observed multiplicity, speciation candidates, source disposal and focused slices PASS\n";
}
void polytomy_outside_copy() {
    Registry registry;
    auto t = parse_newick("(((A,B)S,C,D)S,A)D;", registry, true, false);
    auto dense = build_observations({t}, Intersection::I1);
    auto indexed = build_observations({t}, Intersection::I2);
    // This intentionally documents a pre-existing I1 corner-case omission.
    // Java tests physical outside leaves; a second A is outside this poly-node
    // even though its distinct species set already covers the entire family.
    ensure(dense.partitions.size() == 1 && indexed.partitions.size() == 2,
           "I2 Java physical-outside polytomy admission must not inherit I1 set-difference bug");
    SetPool candidates(Intersection::I2);
    Id ab = candidates.intern(bitset_of({registry.find("A"), registry.find("B")}));
    Id cd = candidates.intern(bitset_of({registry.find("C"), registry.find("D")}));
    ensure(split_weight(candidates, ab, cd, indexed) == 2,
           "non-root polytomy must contribute its two rooted sister triplets");
    auto root = parse_newick("((A,B)S,C,D)S;", registry, false, false);
    ensure(build_observations({root}, Intersection::I2).partitions.size() == 1,
           "actual root polytomy must preserve Java observation admission");
    std::cout << "I2 Java parity correction: non-root polytomy with duplicated outside species PASS\n";
}
bool same_ordered_splits(const CandidateSpace &a, const CandidateSpace &b) {
    if (a.splits.size() != b.splits.size())
        return false;
    for (size_t i = 0; i < a.splits.size(); ++i) {
        const auto &x = a.splits[i], &y = b.splits[i];
        if (x.parent != y.parent || x.left != y.left || x.right != y.right)
            return false;
    }
    return true;
}
CandidateSpace cross_fixture(Id n, bool collisions) {
    CandidateSpace space(n, Intersection::I2);
    // Recreate even the root with the test fingerprints, so residual hashes
    // remain additive. Zero entropy simulates collisions in BOTH seeds without
    // corrupting the hash table after interning.
    space.sets = SetPool(Intersection::I2);
    space.root = none;
    std::vector<Id> leaves;
    for (Id round = 0; round < 3; ++round)
        for (Id taxon = 0; taxon < n; ++taxon)
            leaves.push_back(round % 2 ? n - taxon - 1 : taxon);
    auto source = std::make_shared<IndexedTree>(std::move(leaves));
    auto add = [&](uint32_t mask, bool root) {
        bool complement = !root && mask % 3 == 1;
        std::vector<RangeSpan> ranges;
        for (uint32_t p = 0; p < source->leaves.size(); ++p) {
            bool member = (mask >> source->leaves[p]) & 1;
            if (member != complement) {
                if (!ranges.empty() && ranges.back().hi == p)
                    ++ranges.back().hi;
                else
                    ranges.push_back({p, p + 1});
            }
        }
        auto taxa = physical_members(*source, ranges, complement);
        auto hash = indexed_fingerprint(taxa);
        if (collisions) {
            hash.sums.fill(hash.count);
            hash.xors.fill(hash.count % 2);
        }
        Id id = space.sets.intern_ranges(source, ranges, complement, hash);
        space.eligible.resize(space.sets.records.size(), false);
        if (root)
            space.root = id;
        else if (id != space.root)
            space.eligible[id] = true;
        return id;
    };
    const uint32_t full = (uint32_t(1) << n) - 1;
    add(full, true);
    for (uint32_t mask = 1; mask < full; ++mask) {
        Id first = add(mask, false);
        ensure(first == add(mask, false), "cross fixture repeated tuple must deduplicate");
    }
    // A pre-existing transition is intentionally repeated by cross construction.
    Id left = add(1, false), right = add(full ^ 1, false);
    space.add_split(space.root, left, right);
    space.add_split(space.root, right, left);
    ensure(space.splits.size() == 1, "cross fixture existing split deduplication");
    if (collisions) {
        Id first_pair = add(3, false), second_pair = add(5, false);
        ensure(first_pair != second_pair &&
                   space.sets.fingerprints[first_pair].sums ==
                       space.sets.fingerprints[second_pair].sums &&
                   space.sets.fingerprints[first_pair].xors ==
                       space.sets.fingerprints[second_pair].xors,
               "cross fixture must force exact full-fingerprint collisions");
    }
    return space;
}
void indexed_cuda_cross(const CandidateSpace &base, Config cfg) {
    CandidateSpace cpu = base, threaded = base;
    Config host = cfg;
    host.compute = Config::CPU;
    host.threads = 1;
    cpu.add_cross(host);
    host.threads = 4;
    threaded.add_cross(host);
    ensure(same_ordered_splits(cpu, threaded), "CPU indexed cross-tree worker order");
    CandidateSpace direct = base;
    auto generated = cuda_cross_candidates(base, cfg); // No host fallback can satisfy this call.
    for (const auto &s : generated)
        direct.add_split(s.parent, s.left, s.right);
    ensure(same_ordered_splits(cpu, direct),
           "direct CUDA indexed cross-tree transition IDs/order differ from CPU");
    CandidateSpace routed = base;
    routed.add_cross(cfg);
    ensure(same_ordered_splits(cpu, routed), "GPU-mode indexed cross route differs from CPU");
    cpu.finalize();
    direct.finalize();
    routed.finalize();
    ensure(cpu.offsets == direct.offsets && cpu.transitions == direct.transitions &&
               cpu.offsets == routed.offsets && cpu.transitions == routed.transitions,
           "indexed CUDA cross-tree final CSR transition order");
    ensure(direct.sets.arena.empty() && routed.sets.arena.empty(),
           "indexed CUDA cross-tree must not retain dense masks");
}
void cross_fixture_oracle(const CandidateSpace &base, Config cfg) {
    CandidateSpace indexed = base, dense(base.taxa, Intersection::I1);
    for (Id id = 0; id < base.eligible.size(); ++id)
        if (base.eligible[id])
            dense.add_cluster(base.sets.bits(id));
    for (const auto &split : base.splits) {
        Id parent = dense.sets.find(base.sets.bits(split.parent)),
           left = dense.sets.find(base.sets.bits(split.left)),
           right = dense.sets.find(base.sets.bits(split.right));
        ensure(parent != none && left != none && right != none, "cross dense oracle source sets");
        dense.add_split(parent, left, right);
    }
    cfg.compute = Config::CPU;
    dense.add_cross(cfg);
    indexed.add_cross(cfg);
    ensure(dense.splits.size() == indexed.splits.size() && split_keys(dense) == split_keys(indexed),
           "degenerate-hash range cross fixture disagrees with independent dense oracle");
}
void cross_tree(bool gpu) {
    CandidateSpace a(7, Intersection::I1), b(7, Intersection::I2);
    for (unsigned bits = 1; bits < 128; ++bits) {
        a.add_cluster(Bits{bits});
        b.add_cluster(Bits{bits});
    }
    Config cfg;
    cfg.compute = Config::CPU;
    cfg.threads = 4;
    cfg.quiet = true;
    a.add_cross(cfg);
    b.add_cross(cfg);
    ensure(split_keys(a) == split_keys(b), "I2 exact parent-minus-child cross-tree residuals");
    cross_fixture_oracle(cross_fixture(5, false), cfg);
    cross_fixture_oracle(cross_fixture(5, true), cfg);
    if (gpu) {
        cfg.compute = Config::GPU;
        cfg.gpu_strict = true;
        cfg.gpu_dp_cap = 37;
        indexed_cuda_cross(cross_fixture(7, false), cfg);
        cfg.gpu_dp_cap = 1;
        indexed_cuda_cross(cross_fixture(5, true), cfg);
        cfg.gpu_dp_cap = 4096;
        indexed_cuda_cross(cross_fixture(7, true), cfg);
        CandidateSpace empty(201, Intersection::I2);
        indexed_cuda_cross(empty, cfg);
        ensure(cuda_cross_candidates(empty, cfg).empty(), "no eligible sides must emit no joins");
    }
    ensure(b.sets.arena.empty(), "cross-tree I2 construction materialized persistent dense bitsets");
    std::cout << "I2 cross-tree ranges, forced collisions, exact ordered GPU joins and bounded tiles PASS\n";
}
void wide_score(bool gpu) {
    constexpr Id n = 10000;
    std::vector<Id> leaves(n);
    std::iota(leaves.begin(), leaves.end(), 0);
    auto tree = std::make_shared<IndexedTree>(std::move(leaves));
    CandidateSpace space(n, Intersection::I2);
    Id left = range_set(space.sets, tree, {{0, n / 2}}),
       right = range_set(space.sets, tree, {{n / 2, n}});
    space.add_split(space.root, left, right);
    Observations o(Intersection::I2);
    o.child_sets = {range_set(o.sets, tree, {{0, n / 2}}),
                    range_set(o.sets, tree, {{n / 2, n}})};
    o.partitions.push_back({0, 2, UINT32_MAX});
    const Score expected = Score(5000) * 5000 * 9998 / 2 * UINT32_MAX;
    ensure(expected > Score(UINT64_MAX), "wide score oracle must exceed uint64");
    ensure(split_weight(space.sets, left, right, o) == expected, "I2 exact 128-bit host score");
    if (gpu) {
        Config cfg;
        cfg.compute = Config::GPU;
        cfg.intersection = Intersection::I2;
        cfg.gpu_strict = true;
        cfg.quiet = true;
        compare_cuda(space, o, cfg); // Auto must select exact >64-bit accumulation.
        cfg.score_type = "int128";
        compare_cuda(space, o, cfg);
        // Forty-nine partitions, almost all above 64 bits on their own, share
        // one width class, so the range-pruned kernel's lanes each carry a
        // two-limb sum into the warp reduction.
        Observations many(Intersection::I2);
        for (Id cut = 100; cut < n / 2; cut += 100) {
            const uint64_t offset = many.child_sets.size();
            many.child_sets.push_back(range_set(many.sets, tree, {{0, cut}}));
            many.child_sets.push_back(range_set(many.sets, tree, {{cut, n}}));
            many.partitions.push_back({offset, 2, UINT32_MAX});
        }
        ensure(split_weight(space.sets, left, right, many) > Score(UINT64_MAX) * 32,
               "wide pruned oracle must need several limbs per lane");
        setenv("STELAR_COMPACT_KERNEL", "pruned", 1);
        try {
            for (const char *type : {"auto", "int128"}) {
                cfg.score_type = type;
                compare_cuda(space, many, cfg);
            }
        } catch (...) {
            unsetenv("STELAR_COMPACT_KERNEL");
            throw;
        }
        unsetenv("STELAR_COMPACT_KERNEL");
    }
    std::cout << "I2 true >64-bit rooted-triplet weight PASS (" << score_string(expected) << ")\n";
}
void streamed_focus(bool gpu) {
    if (!gpu)
        return;
    // Every novel singleton exemplar retains its own original ordering. The
    // combined occurrence indexes exceed 1 MiB, while a single focused stage
    // fits easily. Repeated AB sets are interned only once across the forest.
    Observations o(Intersection::I2);
    Id ab = none;
    for (Id i = 0; i < 100; ++i) {
        std::vector<Id> leaves(1001);
        for (size_t p = 0; p < 1000; ++p)
            leaves[p] = p % 2;
        leaves[1000] = 190000 + i;
        auto source = std::make_shared<IndexedTree>(std::move(leaves));
        if (ab == none)
            ab = range_set(o.sets, source, {{0, 1000}});
        Id outside = range_set(o.sets, source, {{1000, 1001}});
        o.partitions.push_back({o.child_sets.size(), 2, 9});
        o.child_sets.push_back(ab);
        o.child_sets.push_back(outside);
    }
    size_t occurrence_bytes = 0;
    for (const auto &tree : o.sets.indexed_trees)
        occurrence_bytes += sizeof(Id) * (tree->leaves.size() + tree->positions.size() +
                                          tree->previous.size());
    ensure(occurrence_bytes > (size_t(1) << 20), "streamed test must exceed 1 MiB cap");
    Config cfg;
    cfg.compute = Config::GPU;
    cfg.intersection = Intersection::I2;
    cfg.gpu_strict = true;
    cfg.gpu_treewalk_cap_mb = 1;
    cfg.quiet = true;
    auto device = make_cuda_focus(o, 200000, cfg);
    ensure(bool(device), "I2 streamed CUDA focus unavailable");
    for (Id x : {Id(190000), Id(190050), Id(190099)}) {
        std::vector<Id> selected = {1, 0, 190025, 190080};
        for (int pass = 0; pass < 3; ++pass) {
            if (pass == 1)
                selected.resize(2);
            if (pass == 2)
                selected = {190025, 0, 1, 190080};
            auto expected = cpu_focus(o, 200000, x, selected);
            auto actual = device->focus(x, selected);
            ensure(expected.pair == actual.pair && expected.sister == actual.sister,
                   "I2 bounded nonresident selected-cache staging differs from CPU");
        }
    }
    const std::vector<Id> queries = {190000, 190050, 190000, 190099, 190098};
    for (const auto &selected : {std::vector<Id>{1, 0, 190025, 190080},
                                 std::vector<Id>{0, 1},
                                 std::vector<Id>{190025, 0, 1, 190080}}) {
        for (int repeat = 0; repeat < 2; ++repeat) {
            auto actual = device->focus_batch(queries, selected);
            ensure(actual.size() == queries.size(), "I2 staged batch result count");
            for (size_t i = 0; i < queries.size(); ++i) {
                auto expected = cpu_focus(o, 200000, queries[i], selected);
                ensure(actual[i].pair == expected.pair && actual[i].sister == expected.sister,
                       "I2 staged batched slice/cache reuse differs from CPU");
            }
        }
    }
    ensure(o.sets.arena.empty(), "nonresident I2 support converted to persistent masks");
    std::cout << "I2 bounded 1 MiB nonresident focused index/cache staging PASS\n";
}
} // namespace
// The S2/S3 CUDA weight paths (shared identical trees, no cherries, tight
// 64-bit bound, walks that classify one side into the other's two sets, flat
// single-copy layout with sides moved into one tree) must give every weight
// of the CPU oracle, for splits scored by blocks and by threads, with
// incomplete trees, candidate trees that repeat genes and, with `copies`,
// multi-copy gene trees on the compact path. S1 keeps the original kernels.
std::string random_newick(std::vector<std::string> names, std::mt19937 &random) {
    std::shuffle(names.begin(), names.end(), random);
    std::function<std::string(size_t, size_t)> build = [&](size_t lo, size_t hi) {
        if (hi - lo == 1)
            return names[lo];
        const size_t cut = lo + 1 + random() % (hi - lo - 1);
        return "(" + build(lo, cut) + "," + build(cut, hi) + ")";
    };
    return build(0, names.size()) + ";";
}
void walk_weights(bool gpu, bool copies) {
    if (!gpu)
        return;
    std::mt19937 random(copies ? 20261214 : 20261213);
    Registry registry;
    std::vector<std::string> names;
    for (Id t = 0; t < 48; ++t) {
        names.push_back("t" + std::to_string(t));
        registry.add(names.back());
    }
    std::vector<Tree> genes;
    for (int g = 0; g < 40; ++g) {
        auto present = names;
        if (g % 5 == 0)
            present.resize(30 + g % 11); // incomplete trees leave rows partly empty
        if (copies && g % 3 != 2)        // duplicated species; both children may hold one
            for (int extra = 0; extra < 1 + g % 7; ++extra)
                present.push_back(present[random() % present.size()]);
        genes.push_back(parse_newick(random_newick(present, random), registry, false, false));
    }
    genes.push_back(genes[3]);
    auto observations = build_observations(genes, Intersection::I2);
    CandidateSpace space(registry.size(), Intersection::I2);
    if (!copies)
        for (const auto &t : genes)
            space.add_tree(t, true); // separate candidate trees with the genes' leaf orders
    for (int extra = 0; extra < 400; ++extra) // past 8192 splits: one thread per split
        space.add_tree(parse_newick(random_newick(names, random), registry, false, false), true);
    ensure(space.splits.size() > 8192, "S2/S3 weight fixture needs the per-thread kernel (" +
                                           std::to_string(space.splits.size()) + " splits)");
    Config cfg;
    cfg.quiet = true;
    cfg.threads = 4;
    cfg.intersection = Intersection::I2;
    cfg.compute = Config::GPU;
    cfg.gpu_strict = true;
    std::vector<Id> all(space.splits.size()), few(300);
    std::iota(all.begin(), all.end(), 0);
    std::iota(few.begin(), few.end(), 0);
    const std::string kind = copies ? "multi-copy" : "single-copy";
    for (int mode : {2, 3, 1}) {
        cfg.mode = mode;
        const auto threads = cuda_weights(space, observations, all, cfg);
        const auto blocks = cuda_weights(space, observations, few, cfg);
        for (size_t i = 0; i < all.size(); i += i < few.size() ? 1 : 17) {
            const auto &s = space.splits[i];
            const Score expected = split_weight(space.sets, s.left, s.right, observations);
            const std::string where = ", mode " + std::to_string(mode) + ", split " +
                                      std::to_string(i);
            ensure(threads[i] == expected, kind + " weight mismatch" + where);
            ensure(i >= few.size() || blocks[i] == expected, kind + " block weight mismatch" + where);
        }
    }
    std::cout << "I2 S2/S3 " << (copies ? "multi-copy compact" : "flat single-copy")
              << " CUDA weights by walks, modes 2/3/1 (" << space.splits.size()
              << " splits) PASS\n";
}
// The gene-tree side of the tiled compact I2 weights (CPU only). Interning
// puts a single species in the first family that has it and a shared clade in
// the first family that formed it, so most partitions of family f pair an
// early tree with f, and their stored order is unrelated to the trees. In that
// order greedy batches reload most trees every batch; grouped by tree-block
// pairs they stay within b(b+1)/2 + 1 batches, and every batch fits its share.
void tile_plans() {
    std::mt19937 random(20261220);
    const Id trees = 60;
    const size_t tree_bytes = 1000, item_bytes = 28;
    std::vector<compact_tiles::Trees> pairs;
    for (Id f = 1; f < trees; ++f) {
        for (int k = 0; k < 30; ++k)
            pairs.push_back({f, f});
        for (int k = 0; k < 20; ++k)
            pairs.push_back({0, f}); // a single species beside a clade of f
        for (int k = 0; k < 10; ++k)
            pairs.push_back({Id(random() % (1 + random() % f)), f}); // shared clades
    }
    pairs.push_back({7, 7}); // an item whose children share one tree
    std::vector<Id> items(pairs.size());
    std::iota(items.begin(), items.end(), 0);
    std::shuffle(items.begin(), items.end(), random);
    auto trees_of = [&](Id item) {
        auto p = pairs[item];
        return random() % 2 ? p : compact_tiles::Trees{p.second, p.first};
    };
    std::vector<compact_tiles::Trees> fixed(pairs.size());
    for (Id i = 0; i < pairs.size(); ++i)
        fixed[i] = trees_of(i); // children in either order, fixed per item
    auto sides = [&](Id item) { return fixed[item]; };
    const compact_tiles::Side side(trees, items, item_bytes, sides,
                                   [&](Id) { return tree_bytes; });
    ensure(side.total == trees * tree_bytes + items.size() * item_bytes, "tile side bytes");
    auto check = [&](const std::vector<Id> &order, const std::vector<size_t> &ends,
                     size_t share) {
        size_t begin = 0;
        for (size_t end : ends) {
            std::set<Id> used;
            for (size_t k = begin; k < end; ++k) {
                used.insert(sides(order[k]).first);
                used.insert(sides(order[k]).second);
            }
            ensure(used.size() * tree_bytes + (end - begin) * item_bytes <= share,
                   "tile batch exceeds its share");
            ensure(end > begin, "empty tile batch");
            begin = end;
        }
        ensure(begin == order.size(), "tile batches cover every item");
    };
    ensure(side.batches(items, sides, side.total, "partition").size() == 1,
           "a side that fits stays whole");
    for (size_t share : {size_t(2500), size_t(6000), size_t(12000), size_t(25000)}) {
        const auto plain = side.batches(items, sides, share, "partition");
        check(items, plain, share);
        auto grouped = items;
        const size_t blocks = side.group_partitions(grouped, sides, share);
        auto sorted = grouped;
        std::sort(sorted.begin(), sorted.end());
        for (Id i = 0; i < sorted.size(); ++i)
            ensure(sorted[i] == i, "grouping is a permutation of the partitions");
        const auto ends = side.batches(grouped, sides, share, "partition");
        check(grouped, ends, share);
        ensure(ends.size() <= blocks * (blocks + 1) / 2 + 1,
               "grouped tile batches exceed the block-pair bound (" + std::to_string(ends.size()) +
                   " batches, " + std::to_string(blocks) + " blocks, share " +
                   std::to_string(share) + ")");
        ensure(ends.size() * 4 < plain.size(),
               "grouping must cut the stored-order batches (" + std::to_string(ends.size()) +
                   " vs " + std::to_string(plain.size()) + ")");
    }
    bool refused = false;
    try {
        side.batches(items, sides, 1500, "partition"); // two trees and an item do not fit
    } catch (const CudaMemoryError &) {
        refused = true;
    }
    ensure(refused, "a share below one item's trees is refused");
    {
        // Trees 0 and 1 share a block, tree 2 (over half the share) is alone,
        // and the three do not fit one batch. Items alternating between the
        // partner trees 0 and 1 must still come in two runs, not 10,000.
        const std::vector<size_t> sizes{9000000, 9000000, 20000000};
        std::vector<compact_tiles::Trees> alternating;
        for (int k = 0; k < 10000; ++k)
            alternating.push_back({Id(k % 2), 2});
        std::vector<Id> order(alternating.size());
        std::iota(order.begin(), order.end(), 0);
        auto pair_of = [&](Id item) { return alternating[item]; };
        const compact_tiles::Side big(3, order, item_bytes, pair_of,
                                      [&](Id t) { return sizes[t]; });
        const size_t share = 37000000;
        ensure(big.group_partitions(order, pair_of, share) == 2, "oversized tree is its own block");
        const auto ends = big.batches(order, pair_of, share, "partition");
        ensure(ends.size() <= 3, "partner trees within a block pair must stay together (" +
                                     std::to_string(ends.size()) + " batches)");
    }
    std::cout << "Compact I2 tile plans: block-pair grouping within its bound PASS\n";
}
// Tiled compact I2 on the GPU with the gene-tree side split into several
// batches (cross-tree partitions included) must give the exact weights.
void tiled_weights(bool gpu) {
    if (!gpu)
        return;
    std::mt19937 random(20261221);
    Registry registry;
    std::vector<std::string> names;
    for (Id t = 0; t < 48; ++t) {
        names.push_back("t" + std::to_string(t));
        registry.add(names.back());
    }
    std::vector<Tree> genes;
    for (int g = 0; g < 60; ++g) {
        auto present = names;
        if (g % 5 == 0)
            present.resize(30 + g % 11);
        if (g % 3 != 2)
            for (int extra = 0; extra < 1 + g % 7; ++extra)
                present.push_back(present[random() % present.size()]);
        genes.push_back(parse_newick(random_newick(present, random), registry, false, false));
    }
    genes.push_back(genes[3]);
    auto observations = build_observations(genes, Intersection::I2);
    size_t cross = 0;
    for (const auto &p : observations.partitions)
        cross += observations.sets.range_records[observations.child_sets[p.offset]].tree !=
                 observations.sets.range_records[observations.child_sets[p.offset + 1]].tree;
    ensure(cross > 0, "tiled fixture needs partitions whose children lie in two trees");
    CandidateSpace space(registry.size(), Intersection::I2);
    for (int extra = 0; extra < 60; ++extra)
        space.add_tree(parse_newick(random_newick(names, random), registry, false, false), true);
    Config cfg;
    cfg.threads = 4;
    cfg.intersection = Intersection::I2;
    cfg.compute = Config::GPU;
    cfg.gpu_strict = true;
    std::vector<Id> all(space.splits.size());
    std::iota(all.begin(), all.end(), 0);
    std::vector<Score> expected(all.size());
    for (size_t i = 0; i < all.size(); ++i) {
        const auto &s = space.splits[i];
        expected[i] = split_weight(space.sets, s.left, s.right, observations);
    }
    size_t runs = 0, most = 0;
    for (const char *limit : {"0.06", "0.03", "0.015"})
        for (int mode : {3, 2, 1}) {
            cfg.mode = mode;
            setenv("STELAR_COMPACT_LIMIT_MB", limit, 1);
            std::ostringstream captured;
            auto *previous = std::cerr.rdbuf(captured.rdbuf());
            std::vector<Score> actual;
            try {
                actual = cuda_weights(space, observations, all, cfg);
            } catch (...) {
                std::cerr.rdbuf(previous);
                unsetenv("STELAR_COMPACT_LIMIT_MB");
                throw;
            }
            std::cerr.rdbuf(previous);
            unsetenv("STELAR_COMPACT_LIMIT_MB");
            const std::string text = captured.str(), where = std::string(", limit ") + limit +
                                                            " MiB, mode " + std::to_string(mode);
            ensure(text.find("tiles do not fit") == text.npos, "tiles refused" + where + ":\n" + text);
            const auto at = text.find(" partition batch(es)");
            ensure(at != text.npos, "tiled path not taken" + where + ":\n" + text);
            const auto from = text.rfind(' ', at - 1) + 1;
            const size_t batches = std::stoul(text.substr(from, at - from));
            most = std::max(most, batches);
            for (size_t i = 0; i < all.size(); ++i)
                ensure(actual[i] == expected[i],
                       "tiled weight mismatch" + where + ", split " + std::to_string(i));
            ++runs;
        }
    ensure(most > 2, "fixture never split the gene-tree side (" + std::to_string(most) +
                         " partition batches at most)");
    std::cout << "I2 tiled compact CUDA weights, gene-tree side in up to " << most
              << " batches (" << cross << " cross-tree partitions), " << runs << " runs PASS\n";
}
// The range-pruned compact kernel on data where it skips most pairs: gene
// trees whose clusters are intervals of a lightly shuffled species order (with
// duplicated species placed beside their first copy), and candidate trees on
// that order, the last of which sets the ranks. Every kernel, in one piece
// and in tiles, must give the CPU oracle's weights.
void pruned_weights(bool gpu) {
    if (!gpu)
        return;
    std::mt19937 random(20261220);
    Registry registry;
    std::vector<std::string> names;
    for (Id t = 0; t < 160; ++t) {
        names.push_back("t" + std::to_string(t));
        registry.add(names.back());
    }
    auto interval_newick = [&](const std::vector<std::string> &order) {
        std::function<std::string(size_t, size_t)> build = [&](size_t lo, size_t hi) {
            if (hi - lo == 1)
                return order[lo];
            const size_t cut = lo + 1 + random() % (hi - lo - 1);
            return "(" + build(lo, cut) + "," + build(cut, hi) + ")";
        };
        return build(0, order.size()) + ";";
    };
    auto nearby = [&](std::vector<std::string> order, int swaps) {
        for (int s = 0; s < swaps; ++s) {
            const size_t at = random() % (order.size() - 3);
            std::swap(order[at], order[at + 1 + random() % 3]);
        }
        return order;
    };
    std::vector<Tree> genes;
    for (int g = 0; g < 50; ++g) {
        auto order = nearby(names, 20);
        if (g % 4 == 0)
            order.erase(order.begin() + 40, order.begin() + 40 + g % 9); // incomplete
        if (g % 3 != 2)
            for (int extra = 0; extra < 1 + g % 6; ++extra) {
                const size_t at = random() % order.size();
                order.insert(order.begin() + at + 1, order[at]);
            }
        genes.push_back(parse_newick(interval_newick(order), registry, false, false));
    }
    auto observations = build_observations(genes, Intersection::I2);
    CandidateSpace space(registry.size(), Intersection::I2);
    for (int c = 0; c < 30; ++c)
        space.add_tree(parse_newick(interval_newick(c < 20 ? nearby(names, 10) : names), registry,
                                    false, false), true);
    std::vector<Id> all(space.splits.size());
    std::iota(all.begin(), all.end(), 0);
    std::vector<Score> expected(all.size());
    for (size_t i = 0; i < all.size(); ++i)
        expected[i] = split_weight(space.sets, space.splits[i].left, space.splits[i].right,
                                   observations);
    Config cfg;
    cfg.quiet = true;
    cfg.threads = 4;
    cfg.intersection = Intersection::I2;
    cfg.compute = Config::GPU;
    cfg.gpu_strict = true;
    size_t runs = 0;
    for (const char *limit : {"", "0.05"})
        for (const char *kernel : {"pruned", "thread", "block"})
            for (int mode : {3, 2, 1}) {
                cfg.mode = mode;
                setenv("STELAR_COMPACT_KERNEL", kernel, 1);
                if (*limit)
                    setenv("STELAR_COMPACT_LIMIT_MB", limit, 1);
                std::vector<Score> actual;
                try {
                    actual = cuda_weights(space, observations, all, cfg);
                } catch (...) {
                    unsetenv("STELAR_COMPACT_KERNEL");
                    unsetenv("STELAR_COMPACT_LIMIT_MB");
                    throw;
                }
                unsetenv("STELAR_COMPACT_KERNEL");
                unsetenv("STELAR_COMPACT_LIMIT_MB");
                for (size_t i = 0; i < all.size(); ++i)
                    ensure(actual[i] == expected[i],
                           std::string("range-pruned fixture weight mismatch, kernel ") + kernel +
                               ", mode " + std::to_string(mode) + (*limit ? ", tiled" : "") +
                               ", split " + std::to_string(i));
                ++runs;
            }
    std::cout << "I2 compact CUDA weights on interval clusters (" << space.splits.size()
              << " splits, " << observations.partitions.size()
              << " partitions), pruned/thread/block kernels, one piece and tiles, " << runs
              << " runs PASS\n";
    // Pruned tiles carry 16 more bytes per partition and candidate and a class
    // table, so just below the smallest tile limit that fits them, unpruned
    // tiles still fit. Bisect that limit (in bytes), then score just below it:
    // the weights must be the oracle's, from unpruned tiles.
    cfg.quiet = false;
    cfg.verbosity = 1;
    cfg.mode = 2;
    auto score = [&](double bytes, std::string &text) {
        std::ostringstream limit;
        limit.precision(17);
        limit << bytes / double(1 << 20);
        setenv("STELAR_COMPACT_LIMIT_MB", limit.str().c_str(), 1);
        std::ostringstream captured;
        auto *previous = std::cerr.rdbuf(captured.rdbuf());
        std::vector<Score> actual;
        try {
            actual = cuda_weights(space, observations, all, cfg);
        } catch (...) {
            std::cerr.rdbuf(previous);
            unsetenv("STELAR_COMPACT_LIMIT_MB");
            throw;
        }
        std::cerr.rdbuf(previous);
        unsetenv("STELAR_COMPACT_LIMIT_MB");
        text = captured.str();
        for (size_t i = 0; i < all.size(); ++i)
            ensure(actual[i] == expected[i], "pruned-tile fallback weight mismatch, limit " +
                                                 std::to_string(bytes) + " bytes, split " +
                                                 std::to_string(i));
    };
    const std::string refused = "range-pruned compact I2 tiles do not fit";
    std::string text;
    double fits = 0.05 * (1 << 20), refuses = 0;
    score(fits, text);
    ensure(text.find(" partition batch(es)") != text.npos && text.find(refused) == text.npos,
           "pruned tiles must fit at 0.05 MiB:\n" + text);
    while (fits - refuses > 1) {
        const double middle = std::floor((fits + refuses) / 2);
        score(middle, text);
        (text.find(refused) == text.npos ? fits : refuses) = middle;
    }
    score(refuses, text);
    ensure(text.find(refused) != text.npos &&
               text.find("scoring the tiles without pruning") != text.npos &&
               text.find("using exact indexed CUDA path") == text.npos,
           "just below the pruned tiles' smallest limit (" + std::to_string(fits) +
               " bytes), unpruned tiles must fit:\n" + text);
    std::cout << "I2 compact CUDA weights when pruned tiles do not fit (limit " << refuses
              << " bytes): unpruned tiles PASS\n";
}
int main(int argc, char **argv) {
    try {
        bool gpu = argc > 1 && std::string(argv[1]) == "--gpu";
        if (gpu) {
            std::string reason;
            if (!cuda_available(&reason)) {
                std::cerr << "SKIP: " << reason << '\n';
                return 77;
            }
        }
        index_and_intersections();
        collisions_and_lifetimes();
        multirange_weights(gpu);
        observations_and_candidates(gpu);
        polytomy_outside_copy();
        cross_tree(gpu);
        wide_score(gpu);
        streamed_focus(gpu);
        walk_weights(gpu, false);
        walk_weights(gpu, true);
        tile_plans();
        tiled_weights(gpu);
        pruned_weights(gpu);
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "I2 indexed test failure: " << error.what() << '\n';
        return 1;
    }
}
