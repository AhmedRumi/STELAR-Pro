// Generated temporary overlay of s6.cpp SHA256 38affeb6f5591e90b943590101b13a63e5123d900cb3f0aa668d24db9c706ddc
#include "stelar/core.hpp"
#include "stelar/sparse_placement.hpp"
#include "stelar/dense_placement.hpp"
#include "stelar/compact.hpp"
#if defined(__GLIBC__)
#include <malloc.h>
#endif

#include <array>
#include <climits>
#include <cmath>
#include <numeric>
#include <queue>
#include <sstream>
#include <type_traits>

namespace stelar {
namespace {

void s3_elapsed(const Config &cfg, const std::string &phase,
                std::chrono::steady_clock::time_point start) {
    std::ostringstream message;
    message << "S3 " << phase << ": "
            << std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()
            << " s";
    log(cfg, message.str());
}

// Stable integer node identifiers replace the Java greedy-node graph. Each
// subtree refers to one interval in a shared DFS leaf ordering, rather than
// owning its own array of descendant species.
struct GreedyNode {
    Id taxon = none, left = none, right = none, parent = none;
    uint32_t lo = 0, hi = 0;
    Score pair = 0, left_delta = 0, right_delta = 0;
    bool leaf() const {
        return taxon != none;
    }
};

struct GreedyTree {
    std::vector<GreedyNode> nodes;
    std::vector<Id> leaves, postorder, preorder;
    Id root = none;

    explicit GreedyTree(size_t n) {
        nodes.reserve(2 * n);
        leaves.reserve(n);
    }

    Id leaf(Id taxon) {
        GreedyNode node;
        node.taxon = taxon;
        nodes.push_back(node);
        return static_cast<Id>(nodes.size() - 1);
    }

    Id joint(Id left, Id right) {
        GreedyNode node;
        node.left = left;
        node.right = right;
        nodes.push_back(node);
        Id id = static_cast<Id>(nodes.size() - 1);
        nodes[left].parent = nodes[right].parent = id;
        return id;
    }

    void refresh() {
        leaves.clear();
        postorder.clear();
        preorder.clear();
        std::vector<std::pair<Id, bool>> stack{{root, false}};
        while (!stack.empty()) {
            auto entry = stack.back();
            stack.pop_back();
            GreedyNode &node = nodes[entry.first];
            if (entry.second) {
                node.hi = static_cast<uint32_t>(leaves.size());
                postorder.push_back(entry.first);
                continue;
            }
            node.lo = static_cast<uint32_t>(leaves.size());
            preorder.push_back(entry.first);
            if (node.leaf()) {
                leaves.push_back(node.taxon);
                node.hi = static_cast<uint32_t>(leaves.size());
                postorder.push_back(entry.first);
            } else {
                stack.emplace_back(entry.first, true);
                stack.emplace_back(node.right, false);
                stack.emplace_back(node.left, false);
            }
        }
    }

    void import(const Tree &source, const std::vector<Id> &global_ids) {
        std::vector<Id> mapped(source.nodes.size(), none);
        for (Id id : source.postorder()) {
            const Node &node = source.nodes[id];
            if (node.child == none) {
                if (node.taxon >= global_ids.size())
                    throw std::runtime_error("Invalid S3 backbone species identifier");
                mapped[id] = leaf(global_ids[node.taxon]);
            } else {
                Id first = node.child;
                Id second = source.nodes[first].next;
                if (second == none || source.nodes[second].next != none)
                    throw std::runtime_error("S3 needs binary backbone candidates");
                mapped[id] = joint(mapped[first], mapped[second]);
            }
        }
        root = mapped[source.root];
        refresh();
    }

    Tree export_tree() const {
        Tree tree;
        tree.nodes.reserve(nodes.size());
        std::vector<Id> mapped(nodes.size(), none);
        for (Id id : postorder) {
            const GreedyNode &node = nodes[id];
            mapped[id] = node.leaf() ? tree.add_leaf(node.taxon)
                                     : tree.add_internal({mapped[node.left], mapped[node.right]},
                                                         SPECIATION);
        }
        tree.root = mapped[root];
        tree.index();
        return tree;
    }
};

[[maybe_unused]] Id locate(GreedyTree &tree, Id x, const Focus &focus, JavaRandom &random) {
    const size_t m = focus.selected.size();
    std::vector<Id> local(focus.n, none);
    for (Id i = 0; i < m; ++i)
        local[focus.selected[i]] = i;
    auto support = [&](Id a, Id b, Id c) -> uint64_t {
        if (a == b || a == c || b == c)
            return 0;
        if (c == x) {
            if (a > b)
                std::swap(a, b);
            return focus.pair[size_t(local[a]) * m + local[b]];
        }
        Id sister = a == x ? b : a;
        return focus.sister[size_t(local[c]) * m + local[sister]];
    };
    for (Id id : tree.postorder) {
        GreedyNode &node = tree.nodes[id];
        if (node.leaf()) {
            node.pair = 0;
            continue;
        }
        const GreedyNode &left = tree.nodes[node.left];
        const GreedyNode &right = tree.nodes[node.right];
        Score across = 0, left_delta = 0, right_delta = 0;
        for (uint32_t i = left.lo; i < left.hi; ++i) {
            Id a = tree.leaves[i];
            for (uint32_t j = right.lo; j < right.hi; ++j) {
                Id b = tree.leaves[j];
                across += support(a, b, x);
                left_delta += support(x, a, b);
                right_delta += support(x, b, a);
            }
        }
        node.pair = left.pair + right.pair + across;
        node.left_delta = left_delta;
        node.right_delta = right_delta;
    }
    Score best = 0;
    bool found = false;
    std::vector<Id> ties;
    std::vector<std::pair<Id, Score>> stack{{tree.root, 0}};
    while (!stack.empty()) {
        auto entry = stack.back();
        stack.pop_back();
        const GreedyNode &node = tree.nodes[entry.first];
        Score delta = entry.second + node.pair;
        if (!found || delta > best) {
            found = true;
            best = delta;
            ties.clear();
            ties.push_back(entry.first);
        } else if (delta == best)
            ties.push_back(entry.first);
        if (!node.leaf()) {
            stack.emplace_back(node.right,
                               entry.second + node.right_delta + tree.nodes[node.left].pair);
            stack.emplace_back(node.left,
                               entry.second + node.left_delta + tree.nodes[node.right].pair);
        }
    }
    if (ties.empty())
        throw std::runtime_error("S3 has no placement edge");
    return ties[random.next_int(static_cast<int>(ties.size()))];
}

// The aggregate scorer supplies the same three child-group totals as locate,
// without materializing any backbone-pair table. Keep the original preorder
// and tie list so consuming results in query order preserves the Java RNG.
std::vector<Id> placement_edges(const GreedyTree &tree,
                                const std::vector<PlacementNodeTotals> &totals) {
    if (totals.size() != tree.nodes.size())
        throw std::invalid_argument("S3 placement returned an invalid node count");
    std::vector<Score> pairs(tree.nodes.size(), 0);
    for (Id id : tree.postorder) {
        const GreedyNode &node = tree.nodes[id];
        if (!node.leaf())
            pairs[id] = pairs[node.left] + pairs[node.right] + totals[id][0];
    }
    Score best = 0;
    bool found = false;
    std::vector<Id> ties;
    std::vector<std::pair<Id, Score>> stack{{tree.root, 0}};
    while (!stack.empty()) {
        const auto entry = stack.back();
        stack.pop_back();
        const Id id = entry.first;
        const GreedyNode &node = tree.nodes[id];
        const Score delta = entry.second + pairs[id];
        if (!found || delta > best) {
            found = true;
            best = delta;
            ties.clear();
            ties.push_back(id);
        } else if (delta == best)
            ties.push_back(id);
        if (!node.leaf()) {
            stack.emplace_back(node.right, entry.second + totals[id][2] + pairs[node.left]);
            stack.emplace_back(node.left, entry.second + totals[id][1] + pairs[node.right]);
        }
    }
    if (ties.empty() || ties.size() > INT_MAX)
        throw std::runtime_error("S3 has an invalid placement edge set");
    return ties;
}

std::vector<PlacementBranch> placement_branches(const GreedyTree &tree) {
    std::vector<PlacementBranch> branches(tree.nodes.size());
    for (Id id : tree.postorder) {
        const GreedyNode &node = tree.nodes[id];
        if (!node.leaf()) {
            const GreedyNode &left = tree.nodes[node.left], &right = tree.nodes[node.right];
            branches[id] = {left.lo, left.hi, right.lo, right.hi};
        }
    }
    return branches;
}

// Immutable CSR child memberships are shared by the bounded mutable NNI states.
// Observation frequencies preserve all original-family multiplicities after
// partition deduplication; no triplet tensor or split-by-partition table exists.
//
// A species' memberships are its observed children in increasing order. They
// are kept either as plain 32-bit identifiers or encoded: in blocks of `block`
// memberships, each block starting with its absolute child identifier and
// continuing with LEB128 gaps. Both forms visit the same children in the same
// order. The plain array is decoded on demand for the placement paths that
// read it directly.
struct ColourIndex {
    static constexpr uint64_t block = 4096;
    size_t taxa;
    std::vector<Id> parts, part_of_child;
    std::vector<uint64_t> offsets;
    std::vector<uint32_t> frequency;
    bool encoded = false;
    std::vector<uint8_t> bytes;
    // block_first[taxon]: the species' first block; block_at[b]: its byte.
    std::vector<uint64_t> block_first, block_at;
    // Plain form; empty in the encoded form until plain() decodes it.
    std::vector<Id> memberships;

    static uint32_t varint_size(uint32_t value) {
        return value < (1u << 7) ? 1 : value < (1u << 14) ? 2 : value < (1u << 21) ? 3 :
               value < (1u << 28) ? 4 : 5;
    }
    static uint8_t *write_varint(uint8_t *out, uint32_t value) {
        while (value >= 0x80) {
            *out++ = uint8_t(value | 0x80);
            value >>= 7;
        }
        *out++ = uint8_t(value);
        return out;
    }
    static uint32_t read_varint(const uint8_t *&in) {
        uint32_t value = *in++;
        if (value < 0x80)
            return value;
        value &= 0x7f;
        for (int shift = 7;; shift += 7) {
            const uint32_t byte = *in++;
            value |= (byte & 0x7f) << shift;
            if (byte < 0x80)
                return value;
        }
    }
    // Most gaps take one or two bytes: both are read without a branch on the
    // length (the array is padded, so the second byte always exists).
    static uint32_t read_gap(const uint8_t *&in) {
        const uint32_t word = uint32_t(in[0]) | uint32_t(in[1]) << 8;
        if (__builtin_expect((word & 0x8080) == 0x8080, 0))
            return read_varint(in);
        const uint32_t two = (word >> 7) & 1;
        in += 1 + two;
        return (word & 0x7f) | ((word >> 1) & 0x3f80 & (0u - two));
    }

    ColourIndex(const Observations &observed, size_t n, bool encode = false)
        : taxa(n), offsets(n + 1, 0), encoded(encode) {
        if (observed.child_sets.size() >= none)
            throw std::runtime_error("S3 child membership index exceeds 32-bit identifiers");
        parts.reserve(observed.partitions.size() + 1);
        frequency.reserve(observed.partitions.size());
        parts.push_back(0);
        part_of_child.resize(observed.child_sets.size());
        auto visit_taxa = [&](Id set, const auto &visit) {
            if (observed.sets.indexed()) {
                for (Id taxon : observed.sets.member_ids(set))
                    visit(taxon);
            } else {
                // Keep I1's allocation-free word walk unchanged.
                const uint64_t *words = observed.sets.data(set);
                for (uint32_t w = 0; w < observed.sets.records[set].words; ++w) {
                    uint64_t word = words[w];
                    while (word) {
                        Id taxon = 64 * w + static_cast<Id>(__builtin_ctzll(word));
                        word &= word - 1;
                        visit(taxon);
                    }
                }
            }
        };
        // Children are visited in increasing order, so each species' list is
        // sorted. The encoded lengths need the previous child of each species.
        std::vector<Id> last(encode ? n : 0);
        std::vector<uint64_t> length(encode ? n : 0);
        for (Id p = 0; p < observed.partitions.size(); ++p) {
            const Observation &part = observed.partitions[p];
            if (part.offset != parts.back())
                throw std::runtime_error("S3 observations must use packed child identifiers");
            for (uint32_t c = 0; c < part.children; ++c) {
                Id child = static_cast<Id>(part.offset + c);
                part_of_child[child] = p;
                Id set = observed.child_sets[child];
                visit_taxa(set, [&](Id taxon) {
                    if (taxon >= n)
                        throw std::runtime_error("Invalid S3 observation species");
                    if (encode) {
                        const uint64_t k = offsets[taxon + 1];
                        length[taxon] += varint_size(k % block ? child - last[taxon] : child);
                        last[taxon] = child;
                    }
                    ++offsets[taxon + 1];
                });
            }
            parts.push_back(static_cast<Id>(part.offset + part.children));
            frequency.push_back(part.frequency);
        }
        for (size_t i = 1; i < offsets.size(); ++i)
            offsets[i] += offsets[i - 1];
        if (!encode) {
            memberships.resize(offsets.back());
            std::vector<uint64_t> cursor = offsets;
            for (Id child = 0; child < observed.child_sets.size(); ++child) {
                Id set = observed.child_sets[child];
                visit_taxa(set, [&](Id taxon) { memberships[cursor[taxon]++] = child; });
            }
            return;
        }
        block_first.assign(n + 1, 0);
        std::vector<uint64_t> cursor(n, 0);
        uint64_t total = 0;
        for (size_t taxon = 0; taxon < n; ++taxon) {
            const uint64_t count = offsets[taxon + 1] - offsets[taxon];
            block_first[taxon + 1] = block_first[taxon] + (count + block - 1) / block;
            cursor[taxon] = total;
            total += length[taxon];
        }
        std::vector<uint64_t>().swap(length);
        bytes.resize(total + 8); // read_gap's padding
        block_at.resize(block_first[n]);
        std::vector<uint64_t> seen(n, 0);
        for (Id child = 0; child < observed.child_sets.size(); ++child) {
            Id set = observed.child_sets[child];
            visit_taxa(set, [&](Id taxon) {
                const uint64_t k = seen[taxon]++;
                if (k % block == 0)
                    block_at[block_first[taxon] + k / block] = cursor[taxon];
                uint8_t *out = bytes.data() + cursor[taxon];
                cursor[taxon] = write_varint(out, k % block ? child - last[taxon] : child) -
                                bytes.data();
                last[taxon] = child;
            });
        }
    }

    uint64_t bytes_used() const {
        return encoded ? bytes.size() + 8 * block_at.size() + 8 * block_first.size()
                       : 4 * memberships.size();
    }

    // Calls visit(child) for the memberships [begin, end) of taxon. In the
    // encoded form begin must start a block of the species: its first
    // membership plus a multiple of `block`.
    template <class Visit>
    void visit(Id taxon, uint64_t begin, uint64_t end, Visit &&visit) const {
        if (!encoded) {
            for (uint64_t at = begin; at < end; ++at)
                visit(memberships[at]);
            return;
        }
        const uint64_t into = begin - offsets[taxon];
        if (into % block)
            throw std::logic_error("S3 colour index visit must start a block");
        uint64_t b = block_first[taxon] + into / block;
        for (uint64_t at = begin; at < end; ++b) {
            const uint8_t *in = bytes.data() + block_at[b];
            const uint64_t stop = std::min(end, at + block);
            Id child = read_varint(in);
            visit(child);
            for (++at; at < stop; ++at) {
                child += read_gap(in);
                visit(child);
            }
        }
    }
    template <class Visit> void visit(Id taxon, Visit &&visit_child) const {
        visit(taxon, offsets[taxon], offsets[taxon + 1], visit_child);
    }

    // The plain array, decoded once if the index is encoded.
    const std::vector<Id> &plain(int threads) {
        if (encoded && memberships.size() != offsets.back()) {
            memberships.resize(offsets.back());
            parallel_for(taxa, threads, [&](size_t taxon) {
                uint64_t at = offsets[taxon];
                visit(Id(taxon), [&](Id child) { memberships[at++] = child; });
            });
        }
        return memberships;
    }
};

using SignedScore = __int128;
using GroupScores = std::array<SignedScore, 3>;

struct ColourStateBase {
    virtual ~ColourStateBase() = default;
    virtual GroupScores groups(const GreedyTree &, Id, Id, Id) = 0;
};

template <class Count> class ColourState final : public ColourStateBase {
    const ColourIndex &index;
    std::vector<Count> counts;
    std::vector<int8_t> colours, desired;
    std::vector<uint32_t> marks;
    std::vector<Id> touched;
    GroupScores totals{{0, 0, 0}};
    uint32_t epoch = 0;

    void accumulate(Id part, int sign) {
        SignedScore sa = 0, sb = 0, sc = 0;
        for (Id child = index.parts[part]; child < index.parts[part + 1]; ++child) {
            sa += counts[3ULL * child];
            sb += counts[3ULL * child + 1];
            sc += counts[3ULL * child + 2];
        }
        SignedScore factor = SignedScore(sign) * index.frequency[part];
        for (Id child = index.parts[part]; child < index.parts[part + 1]; ++child) {
            SignedScore a = counts[3ULL * child], b = counts[3ULL * child + 1];
            SignedScore c = counts[3ULL * child + 2];
            totals[0] += factor * a * b * (sc - c);
            totals[1] += factor * a * c * (sb - b);
            totals[2] += factor * b * c * (sa - a);
        }
    }

    void update() {
        if (++epoch == 0) {
            std::fill(marks.begin(), marks.end(), 0);
            epoch = 1;
        }
        touched.clear();
        for (Id taxon = 0; taxon < index.taxa; ++taxon) {
            if (desired[taxon] == colours[taxon])
                continue;
            index.visit(taxon, [&](Id child) {
                Id part = index.part_of_child[child];
                if (marks[part] != epoch) {
                    marks[part] = epoch;
                    touched.push_back(part);
                }
            });
        }
        for (Id part : touched)
            accumulate(part, -1);
        for (Id taxon = 0; taxon < index.taxa; ++taxon) {
            int before = colours[taxon], after = desired[taxon];
            if (before == after)
                continue;
            index.visit(taxon, [&](Id child) {
                size_t base = 3ULL * child;
                if (before >= 0)
                    --counts[base + before];
                if (after >= 0)
                    ++counts[base + after];
            });
            colours[taxon] = static_cast<int8_t>(after);
        }
        for (Id part : touched)
            accumulate(part, 1);
    }

  public:
    explicit ColourState(const ColourIndex &ix)
        : index(ix), counts(3ULL * ix.part_of_child.size(), 0), colours(ix.taxa, -1),
          desired(ix.taxa, -1), marks(ix.frequency.size(), 0) {
        touched.reserve(ix.frequency.size());
    }

    GroupScores groups(const GreedyTree &tree, Id a, Id b, Id c) override {
        std::fill(desired.begin(), desired.end(), int8_t(-1));
        const std::array<Id, 3> groups{{a, b, c}};
        for (int colour = 0; colour < 3; ++colour) {
            const GreedyNode &node = tree.nodes[groups[colour]];
            for (uint32_t pos = node.lo; pos < node.hi; ++pos)
                desired[tree.leaves[pos]] = static_cast<int8_t>(colour);
        }
        update();
        return totals;
    }
};

// One colour state for the whole NNI scan, with all workers inside every
// evaluation: nodes are scored one after another in postorder, so that each
// colouring is an increment of the previous one. The memberships of the
// recoloured species are first sorted into buckets of observed partitions,
// then each bucket is updated by one worker without atomics: a partition's
// triplet terms are removed with its old counts, its counts move, and its
// terms are added back once every count has moved. Each step is exact integer
// arithmetic, so the totals equal ColourState's under any schedule.
//
// The three groups may take any assignment of the three colours. The
// assignment that recolours the fewest species is used and the totals are
// read through it: with colour x the outgroup, totals[2 - x] is the score.
template <class Count> class SharedColourState final : public ColourStateBase {
    struct Unit {
        Id taxon;
        uint64_t begin, end;
    };
    // A membership to move: child | (before + 1) << 32 | (after + 1) << 40.
    using Item = uint64_t;
    struct Bucket {
        std::vector<Id> touched;
        GroupScores sum{{0, 0, 0}};
    };
    const ColourIndex &index;
    const uint64_t serial_work;
    const size_t team;
    std::vector<Count> counts;
    std::vector<int8_t> colours, desired;
    std::vector<uint32_t> marks;
    std::vector<Unit> units;
    std::vector<Id> changed;
    std::vector<std::vector<std::vector<Item>>> scatter; // [worker][bucket]
    std::vector<Bucket> buckets;
    // Buckets are child ranges that start at partition boundaries, so that
    // a partition and all its children belong to one bucket.
    std::vector<Id> bounds;
    GroupScores totals{{0, 0, 0}};
    uint32_t epoch = 0;

    void add_part(Id part, int sign, GroupScores &out) const {
        SignedScore sa = 0, sb = 0, sc = 0;
        for (Id child = index.parts[part]; child < index.parts[part + 1]; ++child) {
            sa += counts[3ULL * child];
            sb += counts[3ULL * child + 1];
            sc += counts[3ULL * child + 2];
        }
        const SignedScore factor = SignedScore(sign) * index.frequency[part];
        for (Id child = index.parts[part]; child < index.parts[part + 1]; ++child) {
            SignedScore a = counts[3ULL * child], b = counts[3ULL * child + 1];
            SignedScore c = counts[3ULL * child + 2];
            out[0] += factor * a * b * (sc - c);
            out[1] += factor * a * c * (sb - b);
            out[2] += factor * b * c * (sa - a);
        }
    }

    // Marks and removes the partitions of the items first touched now, then
    // moves their counts. Called for one bucket by one worker at a time.
    void process(Bucket &bucket, const std::vector<Item> *const *lists, size_t count) {
        for (size_t l = 0; l < count; ++l)
            for (const Item item : *lists[l]) {
                const Id part = index.part_of_child[Id(item)];
                if (marks[part] != epoch) {
                    marks[part] = epoch;
                    bucket.touched.push_back(part);
                    add_part(part, -1, bucket.sum);
                }
            }
        for (size_t l = 0; l < count; ++l)
            for (const Item item : *lists[l]) {
                Count *base = &counts[3ULL * Id(item)];
                const int before = int((item >> 32) & 0xff) - 1, after = int(item >> 40) - 1;
                if (before >= 0)
                    --base[before];
                if (after >= 0)
                    ++base[after];
            }
    }

    void update() {
        if (++epoch == 0) {
            std::fill(marks.begin(), marks.end(), 0);
            epoch = 1;
        }
        changed.clear();
        units.clear();
        // A unit is one block of the encoded index.
        constexpr uint64_t unit_size = ColourIndex::block;
        uint64_t work = 0;
        for (Id taxon = 0; taxon < index.taxa; ++taxon) {
            if (desired[taxon] == colours[taxon])
                continue;
            changed.push_back(taxon);
            for (uint64_t at = index.offsets[taxon]; at < index.offsets[taxon + 1]; at += unit_size)
                units.push_back({taxon, at, std::min(at + unit_size, index.offsets[taxon + 1])});
            work += index.offsets[taxon + 1] - index.offsets[taxon];
        }
        if (changed.empty())
            return;
        const bool split = work >= serial_work && team > 1;
        const size_t workers = split ? team : 1, bucket_count = split ? 4 * team : 1;
        for (size_t b = 0; b < bucket_count; ++b) {
            buckets[b].touched.clear();
            buckets[b].sum = {{0, 0, 0}};
        }
        // Bounded rounds: a partition touched in an earlier round is already
        // removed, so later rounds only move its counts.
        constexpr uint64_t round_work = uint64_t(1) << 22;
        for (size_t first = 0; first < units.size();) {
            size_t last = first;
            for (uint64_t taken = 0; last < units.size() && (last == first || taken < round_work); ++last)
                taken += units[last].end - units[last].begin;
            std::atomic<size_t> next{first};
            auto spread = [&](size_t w) {
                for (auto &list : scatter[w])
                    list.clear();
                for (size_t i; (i = next++) < last;) {
                    const Unit &unit = units[i];
                    const Item tag = Item(colours[unit.taxon] + 1) << 32 |
                                     Item(desired[unit.taxon] + 1) << 40;
                    auto &lists = scatter[w];
                    index.visit(unit.taxon, unit.begin, unit.end, [&](Id child) {
                        const size_t b = bucket_count == 1 ? 0 :
                            size_t(std::upper_bound(bounds.begin() + 1, bounds.end(), child) -
                                   bounds.begin() - 1);
                        lists[b].push_back(tag | child);
                    });
                }
            };
            std::vector<const std::vector<Item> *> lists(workers);
            if (split) {
                parallel_for(workers, int(workers), spread);
                std::atomic<size_t> bucket{0};
                parallel_for(workers, int(workers), [&](size_t) {
                    std::vector<const std::vector<Item> *> mine(workers);
                    for (size_t b; (b = bucket++) < bucket_count;) {
                        for (size_t w = 0; w < workers; ++w)
                            mine[w] = &scatter[w][b];
                        process(buckets[b], mine.data(), workers);
                    }
                });
            } else {
                spread(0);
                lists[0] = &scatter[0][0];
                process(buckets[0], lists.data(), 1);
            }
            first = last;
        }
        auto restore = [&](size_t b) {
            for (Id part : buckets[b].touched)
                add_part(part, 1, buckets[b].sum);
        };
        if (split)
            parallel_for(bucket_count, int(workers), restore);
        else
            restore(0);
        for (Id taxon : changed)
            colours[taxon] = desired[taxon];
        for (size_t b = 0; b < bucket_count; ++b)
            for (int k = 0; k < 3; ++k)
                totals[k] += buckets[b].sum[k];
    }

  public:
    // Evaluations with fewer memberships to update than serial_work stay on
    // the calling thread.
    SharedColourState(const ColourIndex &ix, int worker_count,
                      uint64_t serial = uint64_t(1) << 15)
        : index(ix), serial_work(serial), team(size_t(std::max(1, worker_count))),
          counts(3ULL * ix.part_of_child.size(), 0), colours(ix.taxa, -1), desired(ix.taxa, -1),
          marks(ix.frequency.size(), 0), scatter(team, std::vector<std::vector<Item>>(4 * team)),
          buckets(4 * team) {
        const size_t parts = ix.frequency.size();
        for (size_t b = 0; b < 4 * team; ++b)
            bounds.push_back(ix.parts[parts * b / (4 * team)]);
    }

    GroupScores groups(const GreedyTree &tree, Id a, Id b, Id c) override {
        const std::array<Id, 3> groups{{a, b, c}};
        // present[k][x]: species of group k now holding colour x.
        size_t present[3][3] = {};
        for (int k = 0; k < 3; ++k) {
            const GreedyNode &node = tree.nodes[groups[k]];
            for (uint32_t pos = node.lo; pos < node.hi; ++pos) {
                const int colour = colours[tree.leaves[pos]];
                if (colour >= 0)
                    ++present[k][colour];
            }
        }
        std::array<int, 3> best{{0, 1, 2}}, order{{0, 1, 2}};
        size_t kept = 0;
        bool first = true;
        do {
            const size_t here = present[0][order[0]] + present[1][order[1]] + present[2][order[2]];
            if (first || here > kept) {
                first = false;
                kept = here;
                best = order;
            }
        } while (std::next_permutation(order.begin(), order.end()));
        std::fill(desired.begin(), desired.end(), int8_t(-1));
        for (int k = 0; k < 3; ++k) {
            const GreedyNode &node = tree.nodes[groups[k]];
            for (uint32_t pos = node.lo; pos < node.hi; ++pos)
                desired[tree.leaves[pos]] = static_cast<int8_t>(best[k]);
        }
        update();
        return {{totals[2 - best[2]], totals[2 - best[1]], totals[2 - best[0]]}};
    }
};

// Aggregate rooted-triplet support at backbone nodes without constructing an
// m-by-m table for each placed taxon. A colour denotes one child of a backbone
// vertex; the queried taxon is a fixed third colour. The species memberships
// are the same duplicate-invariant observations used by the exact scorer.
struct PlacementStateBase {
    virtual ~PlacementStateBase() = default;
    virtual std::vector<PlacementNodeTotals> evaluate(const GreedyTree &, Id) = 0;
};

template <class Count> class PlacementState final : public PlacementStateBase {
    struct PartCounts {
        uint64_t total[2]{0, 0};
        uint64_t focused[2]{0, 0};
        uint32_t focus_count = 0;
    };

    const ColourIndex &index;
    std::vector<Count> left, right;
    std::vector<uint8_t> focus_child;
    std::vector<PartCounts> parts;
    std::vector<int8_t> colours;
    GroupScores totals{{0, 0, 0}};

    void change_member(Id child, int colour, int sign) {
        Id part = index.part_of_child[child];
        PartCounts &p = parts[part];
        // An observation without x supplies no triplet relevant to placing x.
        if (!p.focus_count)
            return;
        // For child counts a_j,b_j,x_j, the three partition contributions are
        // sum_j a_j*b_j*(X-x_j), sum_j a_j*x_j*(B-b_j), and
        // sum_j b_j*x_j*(A-a_j). The expressions below are their exact
        // one-membership finite differences. X may exceed one when several
        // original speciation children contain a copy of the queried species.
        uint64_t a = left[child], b = right[child], x = focus_child[child];
        SignedScore factor = SignedScore(sign) * index.frequency[part];
        if (colour == 0) {
            totals[0] += factor * b * (p.focus_count - x);
            totals[1] += factor * x * (p.total[1] - b);
            totals[2] += factor * (p.focused[1] - b * x);
            if (sign > 0)
                ++left[child];
            else
                --left[child];
        } else {
            totals[0] += factor * a * (p.focus_count - x);
            totals[1] += factor * (p.focused[0] - a * x);
            totals[2] += factor * x * (p.total[0] - a);
            if (sign > 0)
                ++right[child];
            else
                --right[child];
        }
        if (sign > 0) {
            ++p.total[colour];
            p.focused[colour] += x;
        } else {
            --p.total[colour];
            p.focused[colour] -= x;
        }
    }

    void recolour(const GreedyTree &tree, Id node, int after) {
        const GreedyNode &subtree = tree.nodes[node];
        for (uint32_t pos = subtree.lo; pos < subtree.hi; ++pos) {
            int before = colours[pos];
            if (before == after)
                continue;
            Id taxon = tree.leaves[pos];
            index.visit(taxon, [&](Id child) {
                if (before >= 0)
                    change_member(child, before, -1);
                if (after >= 0)
                    change_member(child, after, 1);
            });
            colours[pos] = static_cast<int8_t>(after);
        }
    }

  public:
    explicit PlacementState(const ColourIndex &ix)
        : index(ix), left(ix.part_of_child.size(), 0), right(ix.part_of_child.size(), 0),
          focus_child(ix.part_of_child.size(), 0), parts(ix.frequency.size()) {}

    std::vector<PlacementNodeTotals> evaluate(const GreedyTree &tree, Id x) override {
        if (x >= index.taxa)
            throw std::out_of_range("S3 placement query outside species registry");
        if (tree.leaves.size() > std::numeric_limits<Count>::max())
            throw std::length_error("S3 placement colour count is too narrow for backbone");
        // Allocate query-sized scratch before modifying reusable colour counts.
        std::vector<PlacementNodeTotals> result(tree.nodes.size(), {{0, 0, 0}});
        struct Frame {
            Id node;
            bool keep;
            uint8_t stage;
        };
        std::vector<Frame> stack;
        stack.reserve(tree.nodes.size());
        colours.assign(tree.leaves.size(), int8_t(-1));
        for (Id taxon : tree.leaves)
            if (taxon == x)
                throw std::invalid_argument("S3 placement query is already in backbone");
        index.visit(x, [&](Id child) {
            focus_child[child] = 1;
            ++parts[index.part_of_child[child]].focus_count;
        });
        stack.push_back({tree.root, false, 0});
        while (!stack.empty()) {
            Frame frame = stack.back();
            const GreedyNode &node = tree.nodes[frame.node];
            if (node.leaf()) {
                recolour(tree, frame.node, 0);
                if (!frame.keep)
                    recolour(tree, frame.node, -1);
                stack.pop_back();
                continue;
            }
            const GreedyNode &l = tree.nodes[node.left];
            const GreedyNode &r = tree.nodes[node.right];
            const bool heavy_left = l.hi - l.lo >= r.hi - r.lo;
            const Id heavy = heavy_left ? node.left : node.right;
            const Id light = heavy_left ? node.right : node.left;
            if (frame.stage == 0) {
                stack.back().stage = 1;
                stack.push_back({light, false, 0});
            } else if (frame.stage == 1) {
                stack.back().stage = 2;
                stack.push_back({heavy, true, 0});
            } else {
                // All active species now belong to this vertex: heavy in
                // colour 0 and light in colour 1. At most the lighter subtree
                // is recoloured at each level, so each backbone species moves
                // O(log m) times even when the backbone is very unbalanced.
                recolour(tree, light, 1);
                result[frame.node] = {{Score(totals[0]),
                                       Score(totals[heavy_left ? 1 : 2]),
                                       Score(totals[heavy_left ? 2 : 1])}};
                recolour(tree, light, 0);
                if (!frame.keep)
                    recolour(tree, frame.node, -1);
                stack.pop_back();
            }
        }
        index.visit(x, [&](Id child) {
            focus_child[child] = 0;
            --parts[index.part_of_child[child]].focus_count;
        });
        if (totals != GroupScores{{0, 0, 0}})
            throw std::logic_error("S3 placement failed to release colour state");
        return result;
    }
};

size_t placement_state_bytes(const ColourIndex &index, size_t backbone_taxa) {
    // Part sums can exceed the number of selected species when child sets
    // overlap, whereas one child's colour count is bounded by backbone size.
    const size_t count_bytes = backbone_taxa <= UINT16_MAX ? sizeof(uint16_t) : sizeof(uint32_t);
    return index.part_of_child.size() * (2 * count_bytes + sizeof(uint8_t)) +
           index.frequency.size() * 40 + backbone_taxa * sizeof(int8_t);
}

std::unique_ptr<PlacementStateBase> make_placement_state(const ColourIndex &index,
                                                       size_t backbone_taxa) {
    if (backbone_taxa <= UINT16_MAX)
        return std::make_unique<PlacementState<uint16_t>>(index);
    return std::make_unique<PlacementState<uint32_t>>(index);
}

int nni_choice(const GreedyTree &tree, Id parent, ColourStateBase &scorer) {
    const GreedyNode &node = tree.nodes[parent];
    if (node.leaf())
        return 0;
    for (int side = 0; side < 2; ++side) {
        Id child = side == 0 ? node.left : node.right;
        if (tree.nodes[child].leaf())
            continue;
        Id sibling = side == 0 ? node.right : node.left;
        GroupScores scores =
            scorer.groups(tree, tree.nodes[child].left, tree.nodes[child].right, sibling);
        if (scores[1] > scores[0] || scores[2] > scores[0])
            return 1 + 2 * side + (scores[1] >= scores[2] ? 0 : 1);
    }
    return 0;
}

int nni_move_limit(size_t taxa) {
    // Limit accepted improving moves per full guide; stop early at a local optimum.
    const double n = double(taxa);
    return 20 + static_cast<int>(std::sqrt(n) * std::log(n) / std::log(2.0));
}

// Workers share each evaluation (SharedColourState) rather than scoring
// different nodes from stale colourings of their own.
int nni_worker_count(size_t taxa, const Config &cfg) {
    return taxa >= 100 ? std::max(1, cfg.threads) : 1;
}

void refine_nni(GreedyTree &tree, const ColourIndex &index, const Config &cfg) {
    const size_t n = index.taxa;
    const int limit = nni_move_limit(n);
    const int workers = nni_worker_count(n, cfg);
    std::unique_ptr<ColourStateBase> scorer;
    if (n <= UINT16_MAX)
        scorer.reset(new SharedColourState<uint16_t>(index, workers));
    else
        scorer.reset(new SharedColourState<uint32_t>(index, workers));
    // A node's choice depends only on the groups below it, so a cached choice
    // stays valid until a move changes one of those groups. The move is the
    // first improving node in postorder.
    std::vector<int> cache(tree.nodes.size(), INT_MIN);
    int applied = 0;
    for (int move = 0; move < limit; ++move) {
        tree.refresh();
        Id parent = none;
        int choice = 0;
        for (Id node : tree.postorder) {
            if (cache[node] == INT_MIN)
                cache[node] = nni_choice(tree, node, *scorer);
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
        ++applied;
    }
    tree.refresh();
    log(cfg, "S3 triplet NNI: " + std::to_string(applied) + " improving moves (limit " +
        std::to_string(limit) + " per guide)");
}

struct GroupPair {
    double score;
    Id a, b;
};
struct GroupPairLess {
    bool operator()(const GroupPair &x, const GroupPair &y) const {
        if (x.score != y.score)
            return x.score < y.score;
        if (x.a != y.a)
            return x.a < y.a;
        return x.b < y.b;
    }
};

Id group_upgma(GreedyTree &tree, const std::vector<Id> &group, const Matrix &matrix) {
    size_t m = group.size();
    if (m == 1)
        return tree.leaf(group[0]);
    if (m == 2) {
        Id left = tree.leaf(group[0]), right = tree.leaf(group[1]);
        return tree.joint(left, right);
    }
    size_t capacity = 2 * m - 1;
    Matrix similarity(capacity);
    std::vector<Id> roots(capacity), sizes(capacity, 0);
    std::vector<uint8_t> active(capacity, 0);
    std::priority_queue<GroupPair, std::vector<GroupPair>, GroupPairLess> nearest;
    for (Id a = 0; a < m; ++a) {
        roots[a] = tree.leaf(group[a]);
        sizes[a] = 1;
        active[a] = 1;
        for (Id b = 0; b < a; ++b) {
            double score = matrix.get(a, b);
            similarity.set(a, b, score);
            nearest.push({score, b, a});
        }
    }
    for (Id next = static_cast<Id>(m); next < capacity; ++next) {
        while (!nearest.empty() && (!active[nearest.top().a] || !active[nearest.top().b]))
            nearest.pop();
        if (nearest.empty())
            throw std::runtime_error("S3 group UPGMA exhausted pairs");
        GroupPair best = nearest.top();
        nearest.pop();
        Id a = best.a, b = best.b;
        roots[next] = tree.joint(roots[a], roots[b]);
        sizes[next] = sizes[a] + sizes[b];
        active[a] = active[b] = 0;
        for (Id k = 0; k < next; ++k) {
            if (!active[k])
                continue;
            double score =
                (sizes[a] * similarity.get(a, k) + sizes[b] * similarity.get(b, k)) / sizes[next];
            similarity.set(next, k, score);
            nearest.push({score, k, next});
        }
        active[next] = 1;
    }
    return roots.back();
}

// Each group builds a private node array. Appending it later in edge order
// preserves the serial node numbering and all subsequent NNI tie decisions.
Id append_group(GreedyTree &target, const GreedyTree &source) {
    if (source.root == none || target.nodes.size() + source.nodes.size() >= none)
        throw std::runtime_error("Invalid or oversized S3 partition tree");
    const Id offset = static_cast<Id>(target.nodes.size());
    target.nodes.reserve(target.nodes.size() + source.nodes.size());
    for (GreedyNode node : source.nodes) {
        if (node.left != none)
            node.left += offset;
        if (node.right != none)
            node.right += offset;
        if (node.parent != none)
            node.parent += offset;
        target.nodes.push_back(node);
    }
    return source.root + offset;
}

void attach_partition(GreedyTree &tree, Id edge, Id partition) {
    const Id parent = tree.nodes[edge].parent;
    const Id joined = tree.joint(edge, partition);
    tree.nodes[joined].parent = parent;
    if (parent == none)
        tree.root = joined;
    else if (tree.nodes[parent].left == edge)
        tree.nodes[parent].left = joined;
    else if (tree.nodes[parent].right == edge)
        tree.nodes[parent].right = joined;
    else
        throw std::runtime_error("S3 backbone parent changed during grouped attachment");
}

size_t attach_partition_groups(GreedyTree &tree,
                               const std::vector<std::vector<Id>> &groups,
                               const std::vector<Id> &edges,
                               std::vector<Matrix> &matrices, const Config &cfg) {
    std::vector<Id> jobs;
    size_t largest = 1;
    for (Id i = 0; i < groups.size(); ++i)
        if (!groups[i].empty()) {
            jobs.push_back(i);
            largest = std::max(largest, groups[i].size());
        }
    // UPGMA has a triangular (2m-1)-cluster matrix and a lazy pair heap.
    // Conservatively charge 64m^2 bytes per active worker; retained results
    // contain only O(n) nodes. Always permit one oversized group to progress.
    constexpr size_t scratch_budget = size_t(256) << 20;
    const size_t square_limit = scratch_budget / 64;
    const size_t max_workers = largest > square_limit / largest
                                   ? 1
                                   : std::max<size_t>(1, scratch_budget / (64 * largest * largest));
    const int workers = static_cast<int>(std::min<size_t>(
        std::max(1, cfg.threads), std::min(std::max<size_t>(1, jobs.size()), max_workers)));
    std::vector<std::unique_ptr<GreedyTree>> built(groups.size());
    parallel_for(jobs.size(), workers, [&](size_t at) {
        const Id i = jobs[at];
        auto local = std::make_unique<GreedyTree>(groups[i].size());
        local->root = group_upgma(*local, groups[i], matrices[i]);
        matrices[i] = Matrix{}; // No other worker reads this group's matrix.
        built[i] = std::move(local);
    });
    for (Id i : jobs) {
        const Id partition = append_group(tree, *built[i]);
        built[i].reset();
        attach_partition(tree, edges[i], partition);
    }
    log(cfg, "S3 partition UPGMA: " + std::to_string(jobs.size()) + " independent trees, " +
                 std::to_string(workers) + " bounded CPU workers");
    return jobs.size();
}

// All groups are disjoint. In one component, two leaves of a group with k
// leaves there meet at their LCA, which has some number d of the group's
// leaves below it; k - d is precisely the triplet numerator of the induced
// (uncompleted) component and k - 2 its denominator. In DFS order a group's
// leaves below any node are contiguous, and the LCAs of consecutive leaves
// form its virtual tree, so one leaf sweep per component finds every pair
// once. Components are independent and run on all workers; each update adds
// an integer-valued double far below 2^53, so the sums are exact and do not
// depend on the order in which workers apply them.
// DISCO components kept as trees (tests, probes): the read access that
// partition_matrices and backbone_guides need, as CompactComponents offers it.
struct TreeComponents {
    const std::vector<Tree> &trees;
    size_t size() const {
        return trees.size();
    }
    const Tree &tree(size_t c, Tree &) const {
        return trees[c];
    }
    void restricted(size_t c, const std::vector<int> &map, Tree &t) const {
        t = restrict_tree(trees[c], map);
        t.missing.clear();
    }
    void missing(size_t c, const std::vector<Id> &selected, const std::vector<int> &,
                 Bits &out) const {
        out.clear();
        for (Id local = 0; local < selected.size(); ++local)
            if (contains(trees[c].missing, selected[local])) {
                if (out.size() <= local / 64)
                    out.resize(local / 64 + 1, 0);
                out[local / 64] |= uint64_t(1) << (local % 64);
            }
    }
};

template <class Components>
std::vector<Matrix> partition_matrices(const Components &components,
                                       const std::vector<std::vector<Id>> &groups, size_t n,
                                       const Config &cfg) {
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
    std::vector<std::mutex> locks(groups.size());
    std::atomic<size_t> next{0};
    const int workers = std::max(1, std::min<int>(cfg.threads, int(std::min<size_t>(
                                                     components.size(), INT32_MAX))));
    parallel_for(size_t(workers), workers, [&](size_t) {
        struct Item {
            uint32_t group, pos;
            Id local;
            uint32_t depth; // depth of the LCA with the group's previous leaf
        };
        std::vector<Id> species;
        std::vector<uint32_t> gaps, stack, last(groups.size(), 0), total(groups.size(), 0), lo, hi;
        std::vector<Item> items;
        Tree scratch;
        auto depth = [&](uint32_t gap) { return gaps[gap] >> 1; };
        for (size_t c; (c = next++) < components.size();) {
            if (!dense_placement_detail::flatten(components.tree(c, scratch), n, species, gaps))
                throw std::runtime_error("S3 subset-local components must be binary");
            for (Id taxon : species)
                if (group_of[taxon] >= 0)
                    ++total[group_of[taxon]];
            items.clear();
            stack.clear();
            for (uint32_t pos = 0; pos < species.size(); ++pos) {
                if (pos) {
                    const uint32_t gap = pos - 1;
                    while (!stack.empty() && depth(stack.back()) >= depth(gap))
                        stack.pop_back();
                    stack.push_back(gap);
                }
                const int group = group_of[species[pos]];
                if (group < 0 || total[group] < 3)
                    continue;
                uint32_t meet = 0;
                if (last[group])
                    // The strict suffix minima of the gaps hold the LCA of an
                    // earlier leaf and this one: the first at or after it.
                    meet = depth(*std::lower_bound(stack.begin(), stack.end(), last[group] - 1));
                last[group] = pos + 1;
                items.push_back({uint32_t(group), pos, local_of[species[pos]], meet});
            }
            std::stable_sort(items.begin(), items.end(),
                             [](const Item &a, const Item &b) { return a.group < b.group; });
            for (size_t begin = 0; begin < items.size();) {
                const uint32_t group = items[begin].group;
                size_t end = begin + 1;
                while (end < items.size() && items[end].group == group)
                    ++end;
                // Virtual node i joins leaves [lo[i], i) and [i, hi[i]): its
                // range ends at the nearest shallower meetings on either side.
                const uint32_t count = uint32_t(end - begin);
                const Item *run = items.data() + begin;
                lo.assign(count, 0);
                hi.assign(count, count);
                stack.clear();
                for (uint32_t i = 1; i < count; ++i) {
                    // Meetings on one root path have distinct depths.
                    while (!stack.empty() && run[stack.back()].depth > run[i].depth) {
                        hi[stack.back()] = i;
                        stack.pop_back();
                    }
                    lo[i] = stack.empty() ? 0 : stack.back();
                    stack.push_back(i);
                }
                const double k = total[group];
                const double den = k - 2;
                Matrix &nums = matrices[group];
                Matrix &dens = denominators[group];
                std::lock_guard<std::mutex> guard(locks[group]);
                for (uint32_t i = 1; i < count; ++i) {
                    const double num = k - double(hi[i] - lo[i]);
                    for (uint32_t a = lo[i]; a < i; ++a)
                        for (uint32_t b = i; b < hi[i]; ++b) {
                            const Id x = run[a].local, y = run[b].local;
                            nums.set(x, y, nums.get(x, y) + num);
                            dens.set(x, y, dens.get(x, y) + den);
                        }
                }
                begin = end;
            }
            for (const Item &item : items)
                last[item.group] = 0;
            for (Id taxon : species)
                if (group_of[taxon] >= 0)
                    total[group_of[taxon]] = 0;
        }
    });
    parallel_for(matrices.size(), cfg.threads, [&](size_t g) {
        Matrix &num = matrices[g];
        const Matrix &den = denominators[g];
        for (size_t i = 0; i < num.values.size(); ++i)
            num.values[i] = den.values[i] > 0 ? num.values[i] / den.values[i] : 0;
        denominators[g] = Matrix{};
    });
    log(cfg, "S3 partition matrices: " + std::to_string(groups.size()) +
                 " disjoint groups, one leaf sweep per DISCO component");
    return matrices;
}
[[maybe_unused]] std::vector<Matrix> partition_matrices(const std::vector<Tree> &components,
                                       const std::vector<std::vector<Id>> &groups, size_t n,
                                       const Config &cfg) {
    return partition_matrices(TreeComponents{components}, groups, n, cfg);
}

template <class Components>
std::vector<Tree> backbone_guides(const Components &components, const std::vector<Id> &selected,
                                  size_t global_taxa, const Config &cfg,
                                  CandidateSpace *candidates = nullptr) {
    const size_t n = selected.size();
    std::vector<int> map(global_taxa, -1);
    for (Id i = 0; i < n; ++i)
        map[selected[i]] = static_cast<int>(i);
    std::vector<Tree> restricted(components.size());
    parallel_for(components.size(), cfg.threads, [&](size_t i) {
        Tree tree;
        components.restricted(i, map, tree);
        if (tree.root == none)
            return;
        tree.scoped = true;
        components.missing(i, selected, map, tree.missing);
        if (tree.leaves.size() + cardinality(tree.missing) >= 3)
            restricted[i] = std::move(tree);
    });
    restricted.erase(std::remove_if(restricted.begin(), restricted.end(),
                                    [](const Tree &tree) { return tree.root == none; }),
                     restricted.end());
    // S2's similarity: one packed half matrix, from which the completion
    // anchors (the nearest present species, as complete_tree with the rank
    // rows of sorted_rows would choose) are taken before UPGMA consumes it.
    SimilarityMatrix matrix = similarity_matrix(restricted, n, cfg, n >= 64);
    std::vector<std::vector<Id>> anchors =
        completion_anchors(restricted, matrix, true, cfg, nullptr, completion_list_width());
    Tree guide = upgma(std::move(matrix), cfg);
    std::vector<Tree> guides;
    if (!candidates)
        guides.reserve(restricted.size() + 1);
    const size_t batch_size =
        std::max<size_t>(64, std::min<size_t>(256, size_t(std::max(1, cfg.threads)) * 8));
    size_t completed = 0;
    for (size_t from = 0; from < restricted.size(); from += batch_size) {
        const size_t count = std::min(batch_size, restricted.size() - from);
        parallel_for(count, cfg.threads, [&](size_t i) {
            Tree &tree = restricted[from + i];
            if (cardinality(tree.missing))
                complete_tree_anchored(tree, anchors[from + i], n, true);
            std::vector<Id>().swap(anchors[from + i]);
        });
        if (candidates) {
            // Prepare independent tree fingerprints on workers, then intern
            // each tree's candidates in original order for deterministic ties.
            size_t first = from;
            while (first < from + count) {
                while (first < from + count && restricted[first].leaves.size() < 3)
                    ++first;
                size_t end = first;
                while (end < from + count && restricted[end].leaves.size() >= 3)
                    ++end;
                if (first < end)
                    candidates->add_trees(restricted, false, cfg.threads, first, end);
                first = end;
            }
        }
        for (size_t i = 0; i < count; ++i) {
            Tree &tree = restricted[from + i];
            if (tree.leaves.size() >= 3) {
                ++completed;
                if (!candidates)
                    guides.push_back(std::move(tree)); // White-box dump/oracle helper.
            }
            tree = Tree{}; // I2 retains only shared compact membership indexes.
        }
    }
    if (candidates)
        candidates->add_tree(guide, false);
    else
        guides.push_back(std::move(guide));
    log(cfg, "S3 backbone: " + std::to_string(n) + " taxa, " + std::to_string(completed) +
                 " completed duplication-scope components + UPGMA");
    return guides;
}
[[maybe_unused]] std::vector<Tree> backbone_guides(const std::vector<Tree> &components,
                                  const std::vector<Id> &selected, size_t global_taxa,
                                  const Config &cfg, CandidateSpace *candidates = nullptr) {
    return backbone_guides(TreeComponents{components}, selected, global_taxa, cfg, candidates);
}

// Genes: the gene trees, or after the rounds' setup their compact form.
template <class Genes>
InferenceResult backbone_dp(const Genes &genes, const CompactComponents &components,
                            const Registry &registry, const std::vector<Id> &selected,
                            const Config &cfg) {
    auto start = std::chrono::steady_clock::now();
    Registry subset;
    for (Id taxon : selected)
        subset.add(registry.names.at(taxon));
    Observations observed(cfg.intersection);
    {
        std::vector<Tree> restricted =
            restrict_genes(genes, selected, registry.size(), cfg.threads);
        observed = build_observations(restricted, cfg.intersection, cfg.threads);
    } // Compact observations own every membership needed by the weight call.
    observed.sets.freeze();
    s3_elapsed(cfg, "backbone restriction and observations", start);
    start = std::chrono::steady_clock::now();
    CandidateSpace candidates(selected.size(), cfg.intersection);
    backbone_guides(components, selected, registry.size(), cfg, &candidates);
    if (cfg.cross_tree)
        candidates.add_cross(cfg);
    candidates.finalize();
    candidates.freeze();
    s3_elapsed(cfg, "backbone candidate preparation", start);
    start = std::chrono::steady_clock::now();
    InferenceResult result = infer(candidates, observed, subset, cfg);
    s3_elapsed(cfg, "backbone scoring and DP", start);
    return result;
}

// The same local candidate/scoring recipe is shared by the backbone and each
// partition. Observations always come from restricted ORIGINAL tagged genes.
// Completion joins supply candidate splits, exactly as in production S2/S3;
// their weight evidence remains the restricted original genes.
// Genes: the gene trees, or their compact form once S3 has released them.
template <class Genes>
InferenceResult subset_triplet_dp(const Genes &genes,
                                  const CompactComponents &components,
                                  const Registry &registry,
                                  const std::vector<Id> &selected,
                                  const Config &cfg) {
    return backbone_dp(genes, components, registry, selected, cfg);
}

// Append the local DP result without refreshing or replacing the fixed backbone.
// The caller attaches this root to its original edge and refreshes once all
// disjoint groups have been attached, exactly as in production grouped UPGMA.
Id append_partition(GreedyTree &target, const Tree &source,
                    const std::vector<Id> &selected) {
    std::vector<Id> mapped(source.nodes.size(), none);
    for (Id id : source.postorder()) {
        const Node &node = source.nodes[id];
        if (node.child == none) {
            if (node.taxon >= selected.size())
                throw std::runtime_error("Invalid partition species identifier");
            mapped[id] = target.leaf(selected[node.taxon]);
        } else {
            Id left = node.child, right = source.nodes[left].next;
            if (right == none || source.nodes[right].next != none)
                throw std::runtime_error("S3 partition DP needs binary candidates");
            mapped[id] = target.joint(mapped[left], mapped[right]);
        }
    }
    return mapped.at(source.root);
}

template <class Genes>
Id partition_triplet_dp(GreedyTree &target, const Genes &genes,
                        const CompactComponents &components,
                        const Registry &registry, const std::vector<Id> &selected,
                        const Config &cfg) {
    if (selected.empty())
        throw std::invalid_argument("Cannot infer an empty partition");
    if (selected.size() == 1)
        return target.leaf(selected[0]);
    if (selected.size() == 2) {
        Id left = target.leaf(selected[0]);
        Id right = target.leaf(selected[1]);
        return target.joint(left, right);
    }
    log(cfg, "S3 partition triplet DP: " + std::to_string(selected.size()) + " taxa");
    InferenceResult inferred = subset_triplet_dp(genes, components, registry, selected, cfg);
    return append_partition(target, inferred.tree, selected);
}

} // namespace

namespace {
// owned: the caller's gene trees, released once the rounds' setup has read
// them; the backbone restrictions then use their compact form. parsed: the
// gene trees already in that form (genes is then empty); the setup rebuilds
// them one at a time.
std::vector<Tree> generate_s6_from(const std::vector<Tree> &genes, std::vector<Tree> *owned,
                                   CompactGenes *parsed, const Registry &registry,
                                   const Config &cfg, Observations *shared_observations) {
    const size_t n = registry.size();
    if (n <= 100) {
        // The executable routes this case through S2's complete DP pipeline.
        // Keep the helper safe for callers that construct proposals directly.
        throw std::invalid_argument("S3 with at most 100 taxa must use the S2 fallback pipeline");
    }
    if (cfg.rounds < 1)
        throw std::invalid_argument("S3 needs at least one round");
    if (shared_observations &&
        shared_observations->sets.indexed() != (cfg.intersection == Intersection::I2))
        throw std::invalid_argument("S3 shared observations use a different intersection mode");
    const HeldGeneTrees held(genes);
    std::unique_ptr<CompactGeneTrees> rebuilt;
    if (parsed)
        rebuilt = std::make_unique<CompactGeneTrees>(*parsed);
    const GeneTrees &source = parsed ? static_cast<const GeneTrees &>(*rebuilt) : held;
    // Each component as its species in leaf order and its shape bits; its
    // missing species are read from its scope's leaf interval when needed.
    CompactComponents disco =
        parsed ? compact_disco(source, parsed->leaves, n, Scope::DUPLICATION, "S3", cfg)
               : compact_disco(genes, n, Scope::DUPLICATION, "S3", cfg);
    if (disco.size() == 0)
        throw std::runtime_error("S3 needs at least one DISCO component");
    Observations owned_observations(cfg.intersection);
    if (!shared_observations) {
        owned_observations = build_observations(source, cfg.intersection, cfg.threads);
        owned_observations.sets.freeze();
    }
    const Observations &observed = shared_observations ? *shared_observations : owned_observations;
    bool use_cuda = false;
    if (cfg.compute != Config::CPU) {
        std::string reason;
        use_cuda = cuda_available(&reason);
        if (!use_cuda && cfg.gpu_strict)
            throw std::runtime_error(reason);
    }
    log(cfg, "S3 subset-local duplication scope: " + std::to_string(disco.size()) +
                 " observed components retained; aggregate triplet placements (" +
                 (use_cuda ? "CUDA" : "CPU") + ")");
    // Binary gene trees support placement tables built directly on the gene
    // trees; their totals equal the observation-based scorers' exactly.
    DenseForest forest;
    bool dense = false;
    if (use_cuda) {
        const auto start = std::chrono::steady_clock::now();
        // The species in leaf order are the array the DISCO components hold.
        const std::shared_ptr<const std::vector<Id>> leaf_species(disco.positions,
                                                                  &disco.positions->species);
        dense = make_dense_forest(source, n, cfg.threads, forest, &disco.positions->offsets,
                                  leaf_species);
        if (dense)
            log(cfg, "S3 dense placement forest: " + std::to_string(forest.species.size()) +
                         " gene leaves, " + std::to_string(forest.bytes() >> 20) + " MiB" +
                         (forest.species.owned() ? "" : " (species in leaf order shared)"));
        else
            log(cfg, "S3 dense placement needs binary gene trees; observation-based placement");
        s3_elapsed(cfg, "dense placement forest", start);
    }
    CompactGenes compact_genes;
    bool compact = false;
    if (parsed) {
        rebuilt.reset();
        compact_genes = std::move(*parsed);
        compact = true;
    } else
        compact = owned && CompactGenes::build(genes, disco.positions, compact_genes);
    if (compact && owned) {
        const size_t families = genes.size();
        std::vector<Tree>().swap(*owned);
#if defined(__GLIBC__)
        malloc_trim(0);
#endif
        log(cfg, "S3 gene trees released after setup: " + std::to_string(families) +
                     " families kept for backbone restriction as shape and event bits, " +
                     std::to_string(compact_genes.bytes() >> 20) + " MiB");
    } else if (owned)
        log(cfg, "S3 gene trees kept: not all binary");
    // Built after the release, so the gene trees and the colour index are
    // never held together. With dense placement the NNI scorer is its only
    // reader, which walks each species' list in order, so the index is kept
    // encoded. STELAR_S3_COLOUR_INDEX=plain|encoded overrides the choice.
    bool encode_colour = dense;
    if (const char *form = std::getenv("STELAR_S3_COLOUR_INDEX"); form && *form) {
        const std::string value = form;
        if (value != "plain" && value != "encoded")
            throw std::invalid_argument("STELAR_S3_COLOUR_INDEX must be plain or encoded");
        encode_colour = value == "encoded";
    }
    const auto colour_start = std::chrono::steady_clock::now();
    ColourIndex colour(observed, n, encode_colour);
    log(cfg, "S3 colour index: " + std::to_string(colour.offsets.back()) + " memberships, " +
                 std::to_string(colour.bytes_used() >> 20) + " MiB " +
                 (colour.encoded ? "encoded" : "plain"));
    s3_elapsed(cfg, "colour index", colour_start);
    log(cfg, "Temporary S3: partition trees use subset-local triplet DP");
    JavaRandom random(cfg.seed);
    std::vector<Tree> proposals;
    proposals.reserve(cfg.rounds);
    for (int round = 0; round < cfg.rounds; ++round) {
        std::vector<Id> order(n);
        std::iota(order.begin(), order.end(), 0);
        random.shuffle(order);
        size_t m = std::max<size_t>(
            4, std::min(n, static_cast<size_t>(std::sqrt(double(n)) * std::log(double(n)) /
                                               std::log(2.0) / 4.0)));
        std::vector<Id> selected(order.begin(), order.begin() + m);
        GreedyTree tree(n);
        {
            InferenceResult inferred =
                compact ? backbone_dp(compact_genes, disco, registry, selected, cfg)
                        : backbone_dp(genes, disco, registry, selected, cfg);
            tree.import(inferred.tree, selected);
        } // Release backbone trees, cluster tables, transitions and scoring buffers.
        std::vector<Id> edges = tree.preorder;
        std::vector<Id> edge_id(tree.nodes.size(), none);
        std::vector<std::vector<Id>> groups(edges.size());
        for (Id i = 0; i < edges.size(); ++i)
            edge_id[edges[i]] = i;
        auto start = std::chrono::steady_clock::now();
        {
            // The fallback placements read the plain memberships.
            auto view = [&] {
                return PlacementIndexView{colour.taxa, colour.parts, colour.part_of_child,
                                          colour.plain(cfg.threads), colour.offsets,
                                          colour.frequency};
            };
            std::unique_ptr<CudaPlacement> gpu;
            if (dense) {
                try {
                    const std::vector<Id> queries(order.begin() + m, order.end());
                    gpu = make_cuda_dense_placement(forest, tree.leaves, placement_branches(tree),
                                                    queries, cfg);
                } catch (const std::length_error &error) {
                    log(cfg, std::string("S3 dense placement does not fit; observation-based "
                                         "placement: ") + error.what());
                } catch (const CudaMemoryError &error) {
                    log(cfg, std::string("S3 dense placement does not fit; observation-based "
                                         "placement: ") + error.what());
                }
            }
            const bool dense_gpu = bool(gpu);
            if (use_cuda && !gpu) {
                try {
                    gpu = make_cuda_placement(view(), tree.leaves, placement_branches(tree), cfg);
                    if (!gpu && cfg.gpu_strict)
                        throw std::runtime_error("S3 CUDA aggregate placement unavailable");
                } catch (const std::exception &error) {
                    if (cfg.gpu_strict)
                        throw;
                    log(cfg, std::string("S3 CUDA aggregate placement unavailable; CPU fallback: ") +
                                 error.what());
                }
            }
            std::shared_ptr<const SparsePlacementPlan> sparse;
            if (!gpu) {
                try {
                    sparse = make_sparse_placement_plan(view(), tree.leaves, placement_branches(tree));
                    log(cfg, "S3 sparse placement plan: " + std::to_string(sparse->part_ids.size()) +
                        " relevant partitions, " + std::to_string(sparse->virtual_forks) +
                        " virtual forks, " + std::to_string(sparse->detail_count()) +
                        " child rows, " + std::to_string(sparse->bytes()) + " host bytes");
                } catch (const std::length_error &error) {
                    log(cfg, std::string("S3 sparse plan quota; incremental fallback: ") + error.what());
                }
            }
            // Independent queries share immutable memberships. Bound mutable
            // colour states by RAM and returned node totals by a separate quota.
            constexpr size_t state_budget = size_t(256) << 20;
            constexpr size_t result_budget = size_t(16) << 20;
            const size_t per_state = std::max<size_t>(1, placement_state_bytes(colour, m));
            const size_t workers = std::min<size_t>(std::max(1, cfg.threads),
                std::min(std::max<size_t>(1, n - m), std::max<size_t>(1, state_budget / per_state)));
            std::vector<std::unique_ptr<PlacementStateBase>> scorers;
            if (!gpu && !sparse)
                for (size_t i = 0; i < workers; ++i)
                    scorers.push_back(make_placement_state(colour, m));
            const size_t per_result = std::max<size_t>(1, tree.nodes.size() *
                                                           sizeof(PlacementNodeTotals));
            const size_t batch_size = std::max<size_t>(1, std::min<size_t>(
                gpu ? 512 : sparse ? size_t(std::max(1, cfg.threads)) * 8 : workers * 8,
                result_budget / per_result));
            log(cfg, "S3 placement scorer: " + std::string(dense_gpu ? "CUDA dense gene-tree tables" :
                gpu ? "CUDA node aggregates" :
                sparse ? "CPU sparse virtual-tree DP" : "CPU incremental colour DP") +
                "; " + std::to_string(gpu || sparse ? 0 : workers) +
                " CPU states; query batch " + std::to_string(batch_size));
            for (size_t at = m; at < n; at += batch_size) {
                const size_t count = std::min(batch_size, n - at);
                std::vector<Id> queries(order.begin() + at, order.begin() + at + count);
                std::vector<std::vector<Id>> best_edges(count);
                if (gpu) {
                    auto totals = gpu->evaluate(queries);
                    if (totals.size() != count)
                        throw std::runtime_error("S3 CUDA placement returned an invalid batch");
                    parallel_for(count, cfg.threads, [&](size_t i) {
                        best_edges[i] = placement_edges(tree, totals[i]);
                    });
                } else if (sparse) {
                    parallel_for(count, cfg.threads, [&](size_t i) {
                        best_edges[i] = placement_edges(tree, sparse->evaluate(queries[i]));
                    });
                } else {
                    parallel_for(workers, static_cast<int>(workers), [&](size_t worker) {
                        for (size_t i = worker; i < count; i += workers)
                            best_edges[i] = placement_edges(tree, scorers[worker]->evaluate(tree, queries[i]));
                    });
                }
                // Query scores are independent; preserve RNG rejection draws
                // and group insertion order by committing in original order.
                for (size_t i = 0; i < count; ++i) {
                    const auto &ties = best_edges[i];
                    const Id edge = ties[random.next_int(static_cast<int>(ties.size()))];
                    groups[edge_id[edge]].push_back(queries[i]);
                }
            }
        } // Placement states/device buffers have no readers during UPGMA or NNI.
        s3_elapsed(cfg, "fixed-backbone placements", start);
        start = std::chrono::steady_clock::now();
        // Each partition DP releases its restricted forest before scoring.
        size_t nonempty = 0;
        for (size_t i = 0; i < edges.size(); ++i) {
            if (groups[i].empty())
                continue;
            ++nonempty;
            const Id partition =
                compact ? partition_triplet_dp(tree, compact_genes, disco, registry, groups[i], cfg)
                        : partition_triplet_dp(tree, genes, disco, registry, groups[i], cfg);
            attach_partition(tree, edges[i], partition);
        }
        s3_elapsed(cfg, "partition tree construction and attachment", start);
        tree.refresh();
        log(cfg, "S3 round " + std::to_string(round + 1) + "/" + std::to_string(cfg.rounds) + ": " +
                     std::to_string(n - m) + " placements in " + std::to_string(nonempty) +
                     " groups");
        start = std::chrono::steady_clock::now();
        refine_nni(tree, colour, cfg);
        s3_elapsed(cfg, "triplet NNI refinement", start);
        proposals.push_back(tree.export_tree());
    }
    return proposals;
}
} // namespace

std::vector<Tree> generate_s6(const std::vector<Tree> &genes, const Registry &registry,
                              const Config &cfg, Observations *shared_observations) {
    return generate_s6_from(genes, nullptr, nullptr, registry, cfg, shared_observations);
}

std::vector<Tree> generate_s6(std::vector<Tree> &&genes, const Registry &registry,
                              const Config &cfg, Observations *shared_observations) {
    return generate_s6_from(genes, &genes, nullptr, registry, cfg, shared_observations);
}

std::vector<Tree> generate_s6(CompactGenes &&genes, const Registry &registry, const Config &cfg,
                              Observations *shared_observations) {
    const std::vector<Tree> none_held;
    return generate_s6_from(none_held, nullptr, &genes, registry, cfg, shared_observations);
}

} // namespace stelar
