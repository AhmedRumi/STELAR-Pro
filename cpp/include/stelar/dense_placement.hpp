#pragma once

#include "stelar/core.hpp"
#include <algorithm>
#include <atomic>
#include <numeric>

namespace stelar {

// Fixed-backbone placement read directly off the gene trees, with the same
// totals as the observation-based scorers.
//
// For a query species q and a backbone vertex w with sides L and R, every
// binary speciation node u and child c of u containing q adds, with (l, r) the
// distinct L and R species counts of u's other child s and of c itself:
//   across += l_s * r_s, left += l_c * r_s, right += r_c * l_s.
// The pairs (u, c) containing q are the edges on the union of the root paths
// of q's copies. Restrict a gene tree to its backbone copies (T_S). A copy
// joins T_S on the edge above one T_S node y, at a joining node u whose other
// child holds y; nodes below u and unary nodes of T_S add nothing. So the path
// of one copy sums to a top-down prefix over T_S at y, plus l*r of y when u is
// a speciation node. In DFS order the next copy adds only its edges below its
// meeting with the previous copy: nothing if both join T_S at the same node,
// else its own prefix minus the prefix at the T_S LCA of the two entry nodes.
// The prefixes cost O(|T_S|) per backbone vertex and tree, independently of
// the number of queries or of the depth of the gene trees.

// The species of all trees in DFS leaf order: owned, or shared with other
// holders of the same array (the compact gene trees and DISCO components).
class DenseSpecies {
    std::shared_ptr<const std::vector<Id>> data_;
    bool owned_ = false;

  public:
    void own(std::vector<Id> species) {
        data_ = std::make_shared<const std::vector<Id>>(std::move(species));
        owned_ = true;
    }
    void share(std::shared_ptr<const std::vector<Id>> species) {
        data_ = std::move(species);
        owned_ = false;
    }
    bool owned() const {
        return owned_;
    }
    size_t size() const {
        return data_ ? data_->size() : 0;
    }
    const Id *data() const {
        return data_ ? data_->data() : nullptr;
    }
    Id operator[](size_t at) const {
        return (*data_)[at];
    }
    bool operator==(const DenseSpecies &other) const {
        return size() == other.size() && std::equal(data(), data() + size(), other.data());
    }
};

// Each gene tree as its DFS leaf species and, between consecutive leaves, the
// depth and event of their LCA. In a binary tree every internal node is the
// LCA of exactly one consecutive leaf pair, so this is the whole topology.
struct DenseForest {
    size_t taxa = 0;
    std::vector<uint64_t> offsets{0};
    DenseSpecies species;
    // gaps[offsets[t] + i] = (depth << 1) | speciation for leaves i, i + 1.
    // The slot of a tree's last leaf is unused.
    std::vector<uint32_t> gaps;
    size_t trees() const {
        return offsets.size() - 1;
    }
    // Bytes held by the forest itself, without a shared species array.
    size_t bytes() const {
        return offsets.capacity() * sizeof(uint64_t) +
               (species.owned() ? species.size() * sizeof(Id) : 0) +
               gaps.capacity() * sizeof(uint32_t);
    }
};

namespace dense_placement_detail {
// Unary nodes are contracted: they are never observations and do not change
// any child species set. Returns false for a node with three or more children.
inline bool flatten(const Tree &tree, size_t taxa, std::vector<Id> &species,
                    std::vector<uint32_t> &gaps) {
    species.clear();
    gaps.clear();
    if (tree.root == none)
        return true;
    struct Frame {
        Id node;
        uint32_t depth;
        uint8_t stage;
    };
    std::vector<Frame> stack{{tree.root, 0, 0}};
    while (!stack.empty()) {
        const Frame frame = stack.back();
        const Node &node = tree.nodes[frame.node];
        if (node.child == none) {
            if (node.taxon >= taxa)
                throw std::runtime_error("Invalid dense placement species");
            species.push_back(node.taxon);
            stack.pop_back();
            continue;
        }
        const Id first = node.child, second = tree.nodes[first].next;
        if (second == none) {
            stack.back() = {first, frame.depth, 0};
            continue;
        }
        if (tree.nodes[second].next != none)
            return false;
        if (frame.depth >= (UINT32_MAX >> 1))
            throw std::length_error("dense placement gene tree is too deep");
        if (frame.stage == 0) {
            stack.back().stage = 1;
            stack.push_back({first, frame.depth + 1, 0});
        } else if (frame.stage == 1) {
            stack.back().stage = 2;
            gaps.push_back((frame.depth << 1) | uint32_t(node.event == SPECIATION));
            stack.push_back({second, frame.depth + 1, 0});
        } else
            stack.pop_back();
    }
    if (gaps.size() + 1 != species.size())
        throw std::logic_error("dense placement leaf gaps are inconsistent");
    gaps.push_back(0);
    return true;
}
} // namespace dense_placement_detail

// False when some gene tree is not binary after contracting unary nodes; the
// observation-based placement remains exact for polytomies. `leaves`, the
// families' species in leaf order (offsets per family + 1 and species), is
// shared rather than copied when it equals the forest's.
inline bool make_dense_forest(const GeneTrees &genes, size_t taxa, int threads,
                              DenseForest &forest,
                              const std::vector<uint64_t> *leaf_offsets = nullptr,
                              std::shared_ptr<const std::vector<Id>> leaf_species = nullptr) {
    forest = DenseForest{};
    forest.taxa = taxa;
    std::vector<std::vector<Id>> species(genes.size());
    std::vector<std::vector<uint32_t>> gaps(genes.size());
    std::atomic<bool> binary{true};
    parallel_for(genes.size(), threads, [&](size_t t) {
        if (!binary.load())
            return;
        Tree scratch;
        if (!dense_placement_detail::flatten(genes.get(t, scratch), taxa, species[t], gaps[t]))
            binary = false;
    });
    if (!binary)
        return false;
    forest.offsets.resize(genes.size() + 1, 0);
    for (size_t t = 0; t < genes.size(); ++t)
        forest.offsets[t + 1] = forest.offsets[t] + species[t].size();
    std::atomic<bool> same{leaf_species && leaf_offsets && *leaf_offsets == forest.offsets &&
                           leaf_species->size() == forest.offsets.back()};
    if (same)
        parallel_for(genes.size(), threads, [&](size_t t) {
            if (same.load() && !std::equal(species[t].begin(), species[t].end(),
                                           leaf_species->begin() + long(forest.offsets[t])))
                same = false;
        });
    std::vector<Id> own;
    if (!same)
        own.resize(forest.offsets.back());
    forest.gaps.resize(forest.offsets.back());
    parallel_for(genes.size(), threads, [&](size_t t) {
        if (!same)
            std::copy(species[t].begin(), species[t].end(), own.begin() + long(forest.offsets[t]));
        std::copy(gaps[t].begin(), gaps[t].end(), forest.gaps.begin() + long(forest.offsets[t]));
        std::vector<Id>().swap(species[t]);
        std::vector<uint32_t>().swap(gaps[t]);
    });
    if (same)
        forest.species.share(std::move(leaf_species));
    else
        forest.species.own(std::move(own));
    return true;
}

inline bool make_dense_forest(const std::vector<Tree> &genes, size_t taxa, int threads,
                              DenseForest &forest) {
    return make_dense_forest(HeldGeneTrees(genes), taxa, threads, forest);
}

// The internal backbone vertices as DFS rank intervals [lo, mid) | [mid, hi).
struct DenseBackbone {
    size_t outputs = 0;
    std::vector<uint32_t> lo, mid, hi;
    std::vector<Id> output;
    std::vector<int32_t> rank;
    uint32_t width() const {
        return uint32_t(output.size());
    }
};

inline DenseBackbone make_dense_backbone(size_t taxa, const std::vector<Id> &leaves,
                                         const std::vector<PlacementBranch> &branches) {
    if (leaves.size() >= 0xffffu)
        throw std::length_error("dense placement packs backbone counts in 16 bits");
    DenseBackbone backbone;
    backbone.outputs = branches.size();
    backbone.rank.assign(taxa, -1);
    for (uint32_t i = 0; i < leaves.size(); ++i) {
        if (leaves[i] >= taxa || backbone.rank[leaves[i]] >= 0)
            throw std::invalid_argument("invalid dense placement backbone");
        backbone.rank[leaves[i]] = int32_t(i);
    }
    for (Id id = 0; id < branches.size(); ++id) {
        const PlacementBranch &b = branches[id];
        if (b.left_lo == b.left_hi && b.right_lo == b.right_hi)
            continue;
        if (b.left_lo >= b.left_hi || b.left_hi != b.right_lo || b.right_lo >= b.right_hi ||
            b.right_hi > leaves.size())
            throw std::invalid_argument("invalid dense placement backbone intervals");
        backbone.lo.push_back(b.left_lo);
        backbone.mid.push_back(b.left_hi);
        backbone.hi.push_back(b.right_hi);
        backbone.output.push_back(id);
    }
    if (!leaves.empty() && backbone.output.size() + 1 != leaves.size())
        throw std::invalid_argument("dense placement needs a complete binary backbone");
    return backbone;
}

// One gene tree restricted to the backbone for one round. T_S node ids are
// the k backbone copies in DFS order, then k + j for the LCA of copies j and
// j + 1. A term's entry carries bit 31 when the copy's joining node is a
// speciation node; top is none for the first copy of a species in the tree.
struct DenseTerm {
    uint32_t row, entry, top;
};
struct DenseTreePlan {
    uint32_t k = 0;
    std::vector<uint32_t> rank, order, child, kill_offsets, kills;
    std::vector<uint8_t> spec;
    std::vector<DenseTerm> terms;
    void clear() {
        k = 0;
        rank.clear();
        order.clear();
        child.clear();
        kill_offsets.clear();
        kills.clear();
        spec.clear();
        terms.clear();
    }
};

class DenseScratch {
    struct Copy {
        uint32_t row, pos, left, near, join, entry;
    };
    struct Stamp {
        uint32_t epoch = 0, value = 0;
    };
    std::vector<uint32_t> stack_, pair_gap_, leaf_pos_, parent_, depth_, lo_, hi_, up_, cursor_;
    std::vector<Stamp> gap_pair_, last_backbone_, last_copy_;
    std::vector<Copy> copies_, pending_;
    std::vector<std::pair<uint32_t, uint32_t>> kills_;
    uint32_t epoch_ = 0;

    void next_epoch() {
        if (++epoch_ == 0) {
            for (auto *stamps : {&gap_pair_, &last_backbone_, &last_copy_})
                std::fill(stamps->begin(), stamps->end(), Stamp{});
            epoch_ = 1;
        }
    }

  public:
    void plan(const DenseForest &forest, size_t t, const DenseBackbone &backbone,
              const std::vector<int32_t> &row_of, DenseTreePlan &out) {
        constexpr uint32_t absent = UINT32_MAX;
        out.clear();
        const uint64_t base = forest.offsets[t];
        const uint32_t leaves = uint32_t(forest.offsets[t + 1] - base);
        const Id *species = forest.species.data() + base;
        const uint32_t *gaps = forest.gaps.data() + base;
        if (leaves < 2)
            return;
        if (gap_pair_.size() < leaves)
            gap_pair_.resize(leaves);
        if (last_backbone_.size() < forest.taxa) {
            last_backbone_.resize(forest.taxa);
            last_copy_.resize(forest.taxa);
        }
        next_epoch();
        stack_.clear();
        pair_gap_.clear();
        leaf_pos_.clear();
        copies_.clear();
        pending_.clear();
        kills_.clear();
        auto depth = [&](uint32_t gap) { return gaps[gap] >> 1; };
        // The stack holds the strict suffix minima of the gaps left of the
        // current leaf, so the LCA of an earlier leaf p and the current leaf
        // is the first stacked gap at or after p.
        auto meet = [&](uint32_t from) {
            return *std::lower_bound(stack_.begin(), stack_.end(), from);
        };
        // A copy joins T_S below the deeper of its LCAs with the nearest
        // backbone copies on either side (they differ in a binary tree).
        auto resolve = [&](uint32_t left, uint32_t right) {
            for (Copy copy : pending_) {
                if (right != absent) {
                    const uint32_t gap = meet(copy.pos);
                    if (copy.left == absent || depth(gap) > depth(copy.left)) {
                        copy.near = right;
                        copy.join = gap;
                        copies_.push_back(copy);
                        continue;
                    }
                }
                copy.near = left;
                copy.join = copy.left;
                copies_.push_back(copy);
            }
            pending_.clear();
        };
        for (uint32_t pos = 0; pos < leaves; ++pos) {
            if (pos) {
                const uint32_t gap = pos - 1;
                while (!stack_.empty() && depth(stack_.back()) >= depth(gap))
                    stack_.pop_back();
                stack_.push_back(gap);
            }
            const Id s = species[pos];
            const int32_t rank = backbone.rank[s];
            if (rank >= 0) {
                const uint32_t j = uint32_t(leaf_pos_.size());
                if (j) {
                    const uint32_t gap = meet(leaf_pos_.back());
                    gap_pair_[gap] = {epoch_, j - 1};
                    pair_gap_.push_back(gap);
                }
                Stamp &last = last_backbone_[s];
                if (last.epoch == epoch_) {
                    // Consecutive copies of one species: their LCA is a T_S
                    // node, and every T_S node above it counts the species once.
                    const Stamp &pair = gap_pair_[meet(last.value)];
                    if (pair.epoch != epoch_)
                        throw std::logic_error("dense placement kill outside T_S");
                    kills_.push_back({pair.value, uint32_t(rank)});
                }
                last = {epoch_, pos};
                leaf_pos_.push_back(pos);
                out.rank.push_back(uint32_t(rank));
                resolve(j - 1, j);
            } else if (row_of[s] >= 0) {
                Copy copy{uint32_t(row_of[s]), pos, absent, absent, absent, absent};
                if (!leaf_pos_.empty())
                    copy.left = meet(leaf_pos_.back());
                pending_.push_back(copy);
            }
        }
        const uint32_t k = uint32_t(leaf_pos_.size());
        if (k < 2)
            return; // Fewer than two backbone copies support no triplet.
        resolve(k - 1, absent);
        out.k = k;
        // T_S is the Cartesian tree of the pair LCAs by depth. Popped nodes
        // are complete, so the pop order is a postorder.
        const uint32_t nodes = 2 * k - 1;
        parent_.assign(nodes, absent);
        depth_.assign(nodes, UINT32_MAX);
        lo_.resize(nodes);
        hi_.resize(nodes);
        out.child.resize(2 * size_t(k - 1));
        out.spec.resize(k - 1);
        for (uint32_t j = 0; j + 1 < k; ++j) {
            depth_[k + j] = depth(pair_gap_[j]);
            out.spec[j] = uint8_t(gaps[pair_gap_[j]] & 1);
            out.child[2 * j] = j;
            out.child[2 * j + 1] = j + 1;
        }
        for (uint32_t i = 0; i < k; ++i)
            lo_[i] = hi_[i] = i;
        stack_.clear();
        auto pop = [&](uint32_t above) {
            const uint32_t j = stack_.back();
            stack_.pop_back();
            if (above != absent)
                out.child[2 * j + 1] = k + above;
            out.order.push_back(k + j);
            return j;
        };
        for (uint32_t j = 0; j + 1 < k; ++j) {
            uint32_t last = absent;
            while (!stack_.empty() && depth_[k + stack_.back()] > depth_[k + j])
                last = pop(last);
            if (last != absent)
                out.child[2 * j] = k + last;
            stack_.push_back(j);
        }
        for (uint32_t last = absent; !stack_.empty();)
            last = pop(last);
        for (uint32_t v : out.order) {
            const uint32_t j = v - k, a = out.child[2 * j], b = out.child[2 * j + 1];
            parent_[a] = parent_[b] = v;
            lo_[v] = lo_[a];
            hi_[v] = hi_[b];
        }
        out.kill_offsets.assign(k, 0);
        for (const auto &kill : kills_)
            ++out.kill_offsets[kill.first + 1];
        for (uint32_t j = 1; j < k; ++j)
            out.kill_offsets[j] += out.kill_offsets[j - 1];
        out.kills.resize(kills_.size());
        cursor_.assign(out.kill_offsets.begin(), out.kill_offsets.end() - 1);
        for (const auto &kill : kills_)
            out.kills[cursor_[kill.first]++] = kill.second;
        // Binary lifting over T_S for the entry and meeting nodes of copies.
        uint32_t levels = 1;
        while ((uint32_t(1) << levels) < nodes)
            ++levels;
        up_.resize(size_t(levels) * nodes);
        std::copy(parent_.begin(), parent_.end(), up_.begin());
        for (uint32_t level = 1; level < levels; ++level) {
            const uint32_t *below = up_.data() + size_t(level - 1) * nodes;
            uint32_t *here = up_.data() + size_t(level) * nodes;
            for (uint32_t v = 0; v < nodes; ++v)
                here[v] = below[v] == absent ? absent : below[below[v]];
        }
        // The highest T_S node at or above `v` that is still below depth d.
        auto climb = [&](uint32_t v, uint32_t d) {
            for (uint32_t level = levels; level--;) {
                const uint32_t a = up_[size_t(level) * nodes + v];
                if (a != absent && depth_[a] > d)
                    v = a;
            }
            return v;
        };
        auto contains = [&](uint32_t a, uint32_t b) { return lo_[a] <= lo_[b] && hi_[b] <= hi_[a]; };
        auto lca = [&](uint32_t a, uint32_t b) {
            if (contains(a, b))
                return a;
            if (contains(b, a))
                return b;
            for (uint32_t level = levels; level--;) {
                const uint32_t c = up_[size_t(level) * nodes + a];
                if (c != absent && !contains(c, b))
                    a = c;
            }
            return parent_[a];
        };
        // Copies were resolved in DFS order within each backbone gap, and the
        // gaps in DFS order, so copies_ is in DFS order.
        out.terms.reserve(copies_.size());
        for (Copy &copy : copies_) {
            copy.entry = climb(copy.near, depth(copy.join));
            const uint32_t flag = (gaps[copy.join] & 1) << 31;
            const Id s = species[copy.pos];
            Stamp &last = last_copy_[s];
            if (last.epoch != epoch_)
                out.terms.push_back({copy.row, copy.entry | flag, absent});
            else {
                const Copy &previous = copies_[last.value];
                if (previous.join != copy.join)
                    out.terms.push_back({copy.row, copy.entry | flag, lca(previous.entry, copy.entry)});
            }
            last = {epoch_, uint32_t(&copy - copies_.data())};
        }
    }
};

// Exact host evaluation of the dense formulation, for small inputs and as
// the oracle of the CUDA implementation.
inline std::vector<std::vector<PlacementNodeTotals>> dense_placement_cpu(
    const DenseForest &forest, const std::vector<Id> &leaves,
    const std::vector<PlacementBranch> &branches, const std::vector<Id> &queries) {
    const DenseBackbone backbone = make_dense_backbone(forest.taxa, leaves, branches);
    const uint32_t width = backbone.width();
    std::vector<int32_t> row_of(forest.taxa, -1);
    for (uint32_t i = 0; i < queries.size(); ++i) {
        if (queries[i] >= forest.taxa || backbone.rank[queries[i]] >= 0 || row_of[queries[i]] >= 0)
            throw std::invalid_argument("invalid dense placement query");
        row_of[queries[i]] = int32_t(i);
    }
    std::vector<uint64_t> sums(size_t(queries.size()) * width * 3, 0);
    DenseScratch scratch;
    DenseTreePlan plan;
    for (size_t t = 0; t < forest.trees(); ++t) {
        scratch.plan(forest, t, backbone, row_of, plan);
        if (plan.k < 2)
            continue;
        const uint32_t nodes = 2 * plan.k - 1;
        std::vector<uint64_t> l(size_t(nodes) * width), r(l.size()), table(4 * l.size());
        for (uint32_t w = 0; w < width; ++w) {
            auto at = [&](uint32_t v) { return size_t(v) * width + w; };
            auto in_left = [&](uint32_t x) { return backbone.lo[w] <= x && x < backbone.mid[w]; };
            auto in_right = [&](uint32_t x) { return backbone.mid[w] <= x && x < backbone.hi[w]; };
            for (uint32_t i = 0; i < plan.k; ++i) {
                l[at(i)] = in_left(plan.rank[i]);
                r[at(i)] = in_right(plan.rank[i]);
            }
            for (uint32_t v : plan.order) {
                const uint32_t j = v - plan.k, a = plan.child[2 * j], b = plan.child[2 * j + 1];
                l[at(v)] = l[at(a)] + l[at(b)];
                r[at(v)] = r[at(a)] + r[at(b)];
                for (uint32_t q = plan.kill_offsets[j]; q < plan.kill_offsets[j + 1]; ++q) {
                    l[at(v)] -= in_left(plan.kills[q]);
                    r[at(v)] -= in_right(plan.kills[q]);
                }
            }
            const uint32_t root = plan.order.back();
            for (int c = 0; c < 3; ++c)
                table[4 * at(root) + c] = 0;
            table[4 * at(root) + 3] = l[at(root)] * r[at(root)];
            for (size_t i = plan.order.size(); i--;) {
                const uint32_t v = plan.order[i], j = v - plan.k;
                const uint64_t sp = plan.spec[j];
                const uint32_t a = plan.child[2 * j], b = plan.child[2 * j + 1];
                const uint64_t la = l[at(a)], ra = r[at(a)], lb = l[at(b)], rb = r[at(b)];
                const uint64_t *p = &table[4 * at(v)];
                uint64_t *x = &table[4 * at(a)], *y = &table[4 * at(b)];
                x[0] = p[0] + sp * lb * rb, x[1] = p[1] + sp * la * rb, x[2] = p[2] + sp * lb * ra;
                x[3] = la * ra;
                y[0] = p[0] + sp * la * ra, y[1] = p[1] + sp * lb * ra, y[2] = p[2] + sp * la * rb;
                y[3] = lb * rb;
            }
        }
        for (const DenseTerm &term : plan.terms) {
            const uint32_t entry = term.entry & 0x7fffffffu;
            for (uint32_t w = 0; w < width; ++w) {
                const uint64_t *x = &table[4 * (size_t(entry) * width + w)];
                uint64_t *out = &sums[(size_t(term.row) * width + w) * 3];
                out[0] += x[0] + ((term.entry >> 31) ? x[3] : 0);
                out[1] += x[1];
                out[2] += x[2];
                if (term.top != UINT32_MAX) {
                    const uint64_t *y = &table[4 * (size_t(term.top) * width + w)];
                    out[0] -= y[0];
                    out[1] -= y[1];
                    out[2] -= y[2];
                }
            }
        }
    }
    std::vector<std::vector<PlacementNodeTotals>> result(
        queries.size(), std::vector<PlacementNodeTotals>(backbone.outputs, {{0, 0, 0}}));
    for (size_t q = 0; q < queries.size(); ++q)
        for (uint32_t w = 0; w < width; ++w)
            for (int c = 0; c < 3; ++c)
                result[q][backbone.output[w]][c] = sums[(q * width + w) * 3 + c];
    return result;
}

class CudaPlacement;
// CUDA dense placement for the given query species (any order); nullptr when
// CUDA is unavailable. Throws std::length_error or CudaMemoryError when the
// round does not fit, so that callers can use the observation-based scorers.
std::unique_ptr<CudaPlacement> make_cuda_dense_placement(
    const DenseForest &, const std::vector<Id> &backbone_leaves,
    const std::vector<PlacementBranch> &, const std::vector<Id> &queries, const Config &);

} // namespace stelar
