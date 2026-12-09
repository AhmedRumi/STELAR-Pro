// Generated temporary overlay of s6.cpp SHA256 4b16c5dd50704032d577d0f7142547b9f82965f57f3c7d4f730247a8c21bef1b
#include "stelar/core.hpp"
#include "stelar/sparse_placement.hpp"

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
struct ColourIndex {
    size_t taxa;
    std::vector<Id> parts, part_of_child, memberships;
    std::vector<uint64_t> offsets;
    std::vector<uint32_t> frequency;

    ColourIndex(const Observations &observed, size_t n) : taxa(n), offsets(n + 1, 0) {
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
                    ++offsets[taxon + 1];
                });
            }
            parts.push_back(static_cast<Id>(part.offset + part.children));
            frequency.push_back(part.frequency);
        }
        for (size_t i = 1; i < offsets.size(); ++i)
            offsets[i] += offsets[i - 1];
        memberships.resize(offsets.back());
        std::vector<uint64_t> cursor = offsets;
        for (Id child = 0; child < observed.child_sets.size(); ++child) {
            Id set = observed.child_sets[child];
            visit_taxa(set, [&](Id taxon) { memberships[cursor[taxon]++] = child; });
        }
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
            for (uint64_t at = index.offsets[taxon]; at < index.offsets[taxon + 1]; ++at) {
                Id part = index.part_of_child[index.memberships[at]];
                if (marks[part] != epoch) {
                    marks[part] = epoch;
                    touched.push_back(part);
                }
            }
        }
        for (Id part : touched)
            accumulate(part, -1);
        for (Id taxon = 0; taxon < index.taxa; ++taxon) {
            int before = colours[taxon], after = desired[taxon];
            if (before == after)
                continue;
            for (uint64_t at = index.offsets[taxon]; at < index.offsets[taxon + 1]; ++at) {
                size_t base = 3ULL * index.memberships[at];
                if (before >= 0)
                    --counts[base + before];
                if (after >= 0)
                    ++counts[base + after];
            }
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
            for (uint64_t at = index.offsets[taxon]; at < index.offsets[taxon + 1]; ++at) {
                Id child = index.memberships[at];
                if (before >= 0)
                    change_member(child, before, -1);
                if (after >= 0)
                    change_member(child, after, 1);
            }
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
        for (uint64_t at = index.offsets[x]; at < index.offsets[x + 1]; ++at) {
            Id child = index.memberships[at];
            focus_child[child] = 1;
            ++parts[index.part_of_child[child]].focus_count;
        }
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
        for (uint64_t at = index.offsets[x]; at < index.offsets[x + 1]; ++at) {
            Id child = index.memberships[at];
            focus_child[child] = 0;
            --parts[index.part_of_child[child]].focus_count;
        }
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

int nni_worker_count(size_t taxa, const Config &cfg) {
    return taxa >= 100 ? std::max(1, std::min(16, cfg.threads)) : 1;
}

void refine_nni(GreedyTree &tree, const ColourIndex &index, const Config &cfg) {
    const size_t n = index.taxa;
    const int limit = nni_move_limit(n);
    const int workers = nni_worker_count(n, cfg);
    std::vector<std::unique_ptr<ColourStateBase>> scorers;
    for (int i = 0; i < workers; ++i) {
        if (n <= UINT16_MAX)
            scorers.emplace_back(new ColourState<uint16_t>(index));
        else
            scorers.emplace_back(new ColourState<uint32_t>(index));
    }
    std::vector<int> cache(tree.nodes.size(), INT_MIN);
    int applied = 0;
    for (int move = 0; move < limit; ++move) {
        tree.refresh();
        Id parent = none;
        int choice = 0;
        if (workers == 1) {
            for (Id node : tree.postorder) {
                if (cache[node] == INT_MIN)
                    cache[node] = nni_choice(tree, node, *scorers[0]);
                if (cache[node]) {
                    parent = node;
                    choice = cache[node];
                    break;
                }
            }
        } else {
            const size_t window = 24 * workers;
            for (size_t begin = 0; begin < tree.postorder.size(); begin += window) {
                const size_t end = std::min(begin + window, tree.postorder.size());
                const size_t chunk = (end - begin + workers - 1) / workers;
                std::vector<int> choices(end - begin);
                size_t known = end;
                for (size_t i = begin; i < end; ++i) {
                    int value = choices[i - begin] = cache[tree.postorder[i]];
                    if (value != INT_MIN && value != 0 && i < known)
                        known = i;
                }
                bool missing = false;
                for (size_t i = begin; i < known; ++i)
                    if (choices[i - begin] == INT_MIN) {
                        missing = true;
                        break;
                    }
                if (!missing) {
                    if (known < end) {
                        parent = tree.postorder[known];
                        choice = choices[known - begin];
                        break;
                    }
                    continue;
                }
                std::atomic<size_t> earliest{known};
                parallel_for(workers, workers, [&](size_t worker) {
                    size_t first = begin + worker * chunk;
                    size_t last = std::min(end, first + chunk);
                    for (size_t i = first; i < last && i < earliest.load(); ++i) {
                        if (choices[i - begin] != INT_MIN)
                            continue;
                        int candidate = nni_choice(tree, tree.postorder[i], *scorers[worker]);
                        choices[i - begin] = candidate;
                        if (candidate) {
                            size_t current = earliest.load();
                            while (i < current && !earliest.compare_exchange_weak(current, i)) {
                            }
                        }
                    }
                });
                for (size_t i = begin; i < end; ++i)
                    if (choices[i - begin] != INT_MIN)
                        cache[tree.postorder[i]] = choices[i - begin];
                size_t first = earliest.load();
                if (first < end) {
                    parent = tree.postorder[first];
                    choice = choices[first - begin];
                    break;
                }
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

// All groups are disjoint. Accumulate their matrices directly during one
// postorder traversal of each observed component. Small-to-large buckets hold
// only live group leaves; restricted Tree copies are never materialized here.
// At a pair's LCA, k - |descendants in its group| is precisely the triplet
// numerator of the induced (uncompleted) component.
using GroupBuckets = std::unordered_map<Id, std::vector<Id>>;

GroupBuckets accumulate_groups(const Tree &source, Id node, const std::vector<int> &group_of,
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
        accumulate_groups(source, first, group_of, local_of, total, numerator, denominator);
    GroupBuckets right =
        accumulate_groups(source, second, group_of, local_of, total, numerator, denominator);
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

std::vector<Matrix> partition_matrices(const std::vector<Tree> &components,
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
    std::vector<uint32_t> total(groups.size(), 0);
    for (const Tree &source : components) {
        std::fill(total.begin(), total.end(), 0);
        for (Id taxon : source.leaves)
            if (group_of[taxon] >= 0)
                ++total[group_of[taxon]];
        accumulate_groups(source, source.root, group_of, local_of, total, matrices, denominators);
    }
    for (size_t g = 0; g < matrices.size(); ++g) {
        Matrix &num = matrices[g];
        const Matrix &den = denominators[g];
        for (size_t i = 0; i < num.values.size(); ++i)
            num.values[i] = den.values[i] > 0 ? num.values[i] / den.values[i] : 0;
        denominators[g] = Matrix{};
    }
    log(cfg, "S3 partition matrices: " + std::to_string(groups.size()) +
                 " disjoint groups in one DISCO traversal");
    return matrices;
}

std::vector<Tree> backbone_guides(const std::vector<Tree> &components,
                                  const std::vector<Id> &selected, size_t global_taxa,
                                  const Config &cfg, CandidateSpace *candidates = nullptr) {
    const size_t n = selected.size();
    std::vector<int> map(global_taxa, -1);
    for (Id i = 0; i < n; ++i)
        map[selected[i]] = static_cast<int>(i);
    std::vector<Tree> restricted(components.size());
    parallel_for(components.size(), cfg.threads, [&](size_t i) {
        const Tree &source = components[i];
        Tree tree = restrict_tree(source, map);
        if (tree.root == none)
            return;
        tree.scoped = true;
        tree.missing.clear();
        for (Id local = 0; local < n; ++local)
            if (contains(source.missing, selected[local])) {
                if (tree.missing.size() <= local / 64)
                    tree.missing.resize(local / 64 + 1, 0);
                tree.missing[local / 64] |= uint64_t(1) << (local % 64);
            }
        if (tree.leaves.size() + cardinality(tree.missing) >= 3)
            restricted[i] = std::move(tree);
    });
    restricted.erase(std::remove_if(restricted.begin(), restricted.end(),
                                    [](const Tree &tree) { return tree.root == none; }),
                     restricted.end());
    Matrix matrix = triplet_matrix(restricted, n, cfg, n >= 64);
    bool missing = false;
    for (const Tree &tree : restricted)
        if (cardinality(tree.missing)) {
            missing = true;
            break;
        }
    std::vector<Id> rows = missing ? sorted_rows(matrix, cfg) : std::vector<Id>{};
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
                complete_tree(tree, rows, n, true);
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
    std::vector<Id>().swap(rows);
    Tree guide = upgma(std::move(matrix), cfg);
    if (candidates)
        candidates->add_tree(guide, false);
    else
        guides.push_back(std::move(guide));
    log(cfg, "S3 backbone: " + std::to_string(n) + " taxa, " + std::to_string(completed) +
                 " completed duplication-scope components + UPGMA");
    return guides;
}

InferenceResult backbone_dp(const std::vector<Tree> &genes,
                             const std::vector<Tree> &components, const Registry &registry,
                             const std::vector<Id> &selected, const Config &cfg) {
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
InferenceResult subset_triplet_dp(const std::vector<Tree> &genes,
                                  const std::vector<Tree> &components,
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

Id partition_triplet_dp(GreedyTree &target, const std::vector<Tree> &genes,
                        const std::vector<Tree> &components,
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

std::vector<Tree> generate_s6(const std::vector<Tree> &genes, const Registry &registry,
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
    DiscoResult disco = decompose(genes, n, Scope::DUPLICATION, cfg);
    if (disco.trees.empty())
        throw std::runtime_error("S3 needs at least one DISCO component");
    Observations owned_observations(cfg.intersection);
    if (!shared_observations) {
        owned_observations = build_observations(genes, cfg.intersection, cfg.threads);
        owned_observations.sets.freeze();
    }
    const Observations &observed = shared_observations ? *shared_observations : owned_observations;
    ColourIndex colour(observed, n);
    bool use_cuda = false;
    if (cfg.compute != Config::CPU) {
        std::string reason;
        use_cuda = cuda_available(&reason);
        if (!use_cuda && cfg.gpu_strict)
            throw std::runtime_error(reason);
    }
    log(cfg, "S3 subset-local duplication scope: " + std::to_string(disco.trees.size()) +
                 " observed components retained; aggregate triplet placements (" +
                 (use_cuda ? "CUDA" : "CPU") + ")");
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
            InferenceResult inferred = backbone_dp(genes, disco.trees, registry, selected, cfg);
            tree.import(inferred.tree, selected);
        } // Release backbone trees, cluster tables, transitions and scoring buffers.
        std::vector<Id> edges = tree.preorder;
        std::vector<Id> edge_id(tree.nodes.size(), none);
        std::vector<std::vector<Id>> groups(edges.size());
        for (Id i = 0; i < edges.size(); ++i)
            edge_id[edges[i]] = i;
        auto start = std::chrono::steady_clock::now();
        {
            const PlacementIndexView view{colour.taxa, colour.parts, colour.part_of_child,
                                          colour.memberships, colour.offsets, colour.frequency};
            std::unique_ptr<CudaPlacement> gpu;
            if (use_cuda) {
                try {
                    gpu = make_cuda_placement(view, tree.leaves, placement_branches(tree), cfg);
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
                    sparse = make_sparse_placement_plan(view, tree.leaves, placement_branches(tree));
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
            log(cfg, "S3 placement scorer: " + std::string(gpu ? "CUDA node aggregates" :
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
            const Id partition = partition_triplet_dp(
                tree, genes, disco.trees, registry, groups[i], cfg);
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

} // namespace stelar
