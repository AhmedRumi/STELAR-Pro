#pragma once

#include "stelar/core.hpp"
#include <algorithm>
#include <numeric>

namespace stelar {

// One immutable plan per fixed backbone. A partition contributes only at the
// branching vertices of its induced backbone (LCAs of consecutive DFS ranks).
// The common across count is stored once per partition; child rows store its
// subtraction and the two sister counts. Species absent from the backbone
// still query the common partition rows through their original memberships.
template <class Count> struct SparsePlacementBaseRow {
    Id node;
    Count across;
};
template <class Count> struct SparsePlacementChildRow {
    Id node;
    Count remove, left, right;
};
struct SparsePlacementJob {
    Id query, part, child;
    uint32_t frequency;
};

class SparsePlacementPlan {
  public:
    const PlacementIndexView index;
    size_t output_nodes;
    std::vector<Id> selected, part_ids, child_ids;
    std::vector<Id> part_lookup, child_lookup;
    std::vector<uint64_t> part_offsets{0}, child_offsets{0};
    size_t rank_memberships = 0, virtual_forks = 0;
    explicit SparsePlacementPlan(const PlacementIndexView &ix, size_t outputs,
                                 std::vector<Id> backbone)
        : index(ix), output_nodes(outputs), selected(std::move(backbone)) {
        std::sort(selected.begin(), selected.end());
    }
    virtual ~SparsePlacementPlan() = default;
    virtual std::vector<PlacementNodeTotals> evaluate(Id) const = 0;
    virtual size_t bytes() const = 0;
    virtual size_t base_count() const = 0;
    virtual size_t detail_count() const = 0;

    template <class Visit> void jobs(Id taxon, Id query, const Visit &visit) const {
        if (taxon >= index.taxa || std::binary_search(selected.begin(), selected.end(), taxon))
            throw std::invalid_argument("invalid sparse placement species");
        for (uint64_t at = index.offsets[taxon]; at < index.offsets[taxon + 1]; ++at) {
            Id child = index.memberships[at], part = index.part_of_child[child];
            Id p = none, c = none;
            if (!part_lookup.empty()) p = part_lookup[part];
            else {
                auto found = std::lower_bound(part_ids.begin(), part_ids.end(), part);
                if (found != part_ids.end() && *found == part) p = Id(found - part_ids.begin());
            }
            if (p == none)
                continue;
            if (!child_lookup.empty()) c = child_lookup[child];
            else {
                auto found = std::lower_bound(child_ids.begin(), child_ids.end(), child);
                if (found != child_ids.end() && *found == child) c = Id(found - child_ids.begin());
            }
            visit(SparsePlacementJob{query, p, c, index.frequency[part]});
        }
    }
    size_t index_bytes() const {
        return (selected.capacity() + part_ids.capacity() + child_ids.capacity() +
                part_lookup.capacity() + child_lookup.capacity()) * sizeof(Id) +
               (part_offsets.capacity() + child_offsets.capacity()) * sizeof(uint64_t);
    }
};

template <class Count> class SparsePlacementData final : public SparsePlacementPlan {
  public:
    std::vector<SparsePlacementBaseRow<Count>> bases;
    std::vector<SparsePlacementChildRow<Count>> details;
    using SparsePlacementPlan::SparsePlacementPlan;
    size_t bytes() const override {
        return index_bytes() + bases.capacity() * sizeof(bases[0]) +
               details.capacity() * sizeof(details[0]);
    }
    size_t base_count() const override { return bases.size(); }
    size_t detail_count() const override { return details.size(); }
    std::vector<PlacementNodeTotals> evaluate(Id taxon) const override {
        std::vector<PlacementNodeTotals> result(output_nodes, {{0, 0, 0}});
        jobs(taxon, 0, [&](const SparsePlacementJob &job) {
            for (uint64_t i = part_offsets[job.part]; i < part_offsets[job.part + 1]; ++i)
                result[bases[i].node][0] += Score(bases[i].across) * job.frequency;
            if (job.child != none)
                for (uint64_t i = child_offsets[job.child]; i < child_offsets[job.child + 1]; ++i) {
                    const auto &row = details[i];
                    auto &out = result[row.node];
                    out[0] -= Score(row.remove) * job.frequency;
                    out[1] += Score(row.left) * job.frequency;
                    out[2] += Score(row.right) * job.frequency;
                }
        });
        return result;
    }
};

namespace sparse_placement_detail {
// The split boundary of every backbone fork occurs once in DFS order. The
// widest interval between two ranks identifies their LCA. This linear-sized
// segment index avoids a depth-sized ancestor walk on caterpillar backbones.
struct Backbone {
    struct Vertex { Id output; uint32_t lo, hi; };
    size_t base = 1;
    std::vector<Vertex> nodes;
    std::vector<Id> rmq, leaves;
    explicit Backbone(const std::vector<PlacementBranch> &branches, size_t m) : leaves(m) {
        while (base < m)
            base *= 2;
        rmq.assign(2 * base, none);
        for (uint32_t rank = 0; rank < m; ++rank) {
            leaves[rank] = Id(nodes.size());
            nodes.push_back({none, rank, rank + 1});
        }
        for (Id id = 0; id < branches.size(); ++id) {
            const auto &b = branches[id];
            if (b.left_lo == b.left_hi && b.right_lo == b.right_hi)
                continue;
            if (b.left_lo >= b.left_hi || b.left_hi != b.right_lo ||
                b.right_lo >= b.right_hi || b.right_hi > m || rmq[base + b.right_lo] != none)
                throw std::invalid_argument("invalid sparse backbone intervals");
            const Id v = Id(nodes.size());
            nodes.push_back({id, b.left_lo, b.right_hi});
            rmq[base + b.right_lo] = v;
        }
        if (m && nodes.size() != 2 * m - 1)
            throw std::invalid_argument("sparse placement needs a complete binary backbone");
        for (size_t i = base; --i;)
            rmq[i] = wider(rmq[2 * i], rmq[2 * i + 1]);
    }
    Id wider(Id a, Id b) const {
        if (a == none) return b;
        if (b == none) return a;
        return nodes[a].hi - nodes[a].lo >= nodes[b].hi - nodes[b].lo ? a : b;
    }
    Id lca(uint32_t left, uint32_t right) const {
        Id answer = none;
        for (size_t l = base + left + 1, r = base + right + 1; l < r; l >>= 1, r >>= 1) {
            if (l & 1) answer = wider(answer, rmq[l++]);
            if (r & 1) answer = wider(answer, rmq[--r]);
        }
        return answer;
    }
};

template <class Count> std::shared_ptr<const SparsePlacementPlan> build(
    const PlacementIndexView &index, const std::vector<Id> &selected,
    const std::vector<PlacementBranch> &branches, size_t cap) {
    auto plan = std::make_shared<SparsePlacementData<Count>>(index, branches.size(), selected);
    if (index.offsets.size() != index.taxa + 1 || index.parts.empty() ||
        index.parts.back() != index.part_of_child.size() ||
        index.parts.size() != index.frequency.size() + 1 ||
        (!plan->selected.empty() && plan->selected.back() >= index.taxa) ||
        std::adjacent_find(plan->selected.begin(), plan->selected.end()) != plan->selected.end())
        throw std::invalid_argument("invalid sparse placement index");
    Backbone backbone(branches, selected.size());
    struct Member { Id part, child; uint32_t rank; };
    std::vector<Member> members;
    for (Id taxon : selected)
        plan->rank_memberships += index.offsets[taxon + 1] - index.offsets[taxon];
    if (plan->rank_memberships > cap / (2 * sizeof(Member)))
        throw std::length_error("sparse placement ranks exceed host plan quota");
    members.reserve(plan->rank_memberships);
    for (uint32_t rank = 0; rank < selected.size(); ++rank)
        for (uint64_t at = index.offsets[selected[rank]]; at < index.offsets[selected[rank] + 1]; ++at) {
            Id child = index.memberships[at];
            members.push_back({index.part_of_child[child], child, rank});
        }
    std::sort(members.begin(), members.end(), [](const Member &a, const Member &b) {
        return std::tie(a.part, a.rank, a.child) < std::tie(b.part, b.rank, b.child);
    });
    struct Pending { Id child; SparsePlacementChildRow<Count> row; };
    std::vector<Pending> pending;
    plan->details.reserve(std::min(members.size(), cap / (4 * sizeof(plan->details[0]))));
    plan->bases.reserve(std::min(members.size(), cap / (8 * sizeof(plan->bases[0]))));
    auto flush_rows = [&] {
        std::sort(pending.begin(), pending.end(), [](const Pending &a, const Pending &b) {
            return std::tie(a.child, a.row.node) < std::tie(b.child, b.row.node);
        });
        for (const auto &entry : pending) {
            if (plan->child_ids.empty() || plan->child_ids.back() != entry.child) {
                if (!plan->child_ids.empty()) plan->child_offsets.push_back(plan->details.size());
                plan->child_ids.push_back(entry.child);
            }
            plan->details.push_back(entry.row);
        }
        pending.clear();
    };
    auto quota = [&] {
        if (plan->bytes() + members.capacity() * sizeof(Member) +
            pending.capacity() * sizeof(Pending) * 2 > cap)
            throw std::length_error("sparse placement coefficients exceed host plan quota");
    };
    auto narrow = [](Score value) {
        if (value > std::numeric_limits<Count>::max())
            throw std::overflow_error("sparse placement coefficient width exceeded");
        return static_cast<Count>(value);
    };
    // Only one partition's virtual topology and histograms are live at a time.
    for (size_t begin = 0; begin < members.size();) {
        size_t end = begin + 1;
        while (end < members.size() && members[end].part == members[begin].part) ++end;
        std::vector<uint32_t> ranks;
        for (size_t i = begin; i < end; ++i)
            if (ranks.empty() || ranks.back() != members[i].rank) ranks.push_back(members[i].rank);
        if (ranks.size() < 2) { begin = end; continue; }
        std::vector<Id> vertices;
        for (uint32_t rank : ranks) vertices.push_back(backbone.leaves[rank]);
        for (size_t i = 1; i < ranks.size(); ++i)
            vertices.push_back(backbone.lca(ranks[i - 1], ranks[i]));
        std::sort(vertices.begin(), vertices.end(), [&](Id a, Id b) {
            const auto &u = backbone.nodes[a], &v = backbone.nodes[b];
            return u.lo != v.lo ? u.lo < v.lo : u.hi > v.hi;
        });
        vertices.erase(std::unique(vertices.begin(), vertices.end()), vertices.end());
        const Id part = members[begin].part;
        plan->part_ids.push_back(part);
        if (index.parts[part + 1] - index.parts[part] == 2) {
            // Normal resolved genes are binary. Prefix counts over their small
            // observed backbone ranks avoid one hash table per virtual vertex.
            std::vector<uint32_t> prefix[2];
            prefix[0].assign(ranks.size() + 1, 0);
            prefix[1].assign(ranks.size() + 1, 0);
            size_t at = begin;
            for (size_t i = 0; i < ranks.size(); ++i) {
                prefix[0][i + 1] = prefix[0][i];
                prefix[1][i + 1] = prefix[1][i];
                while (at < end && members[at].rank == ranks[i]) {
                    ++prefix[members[at].child - index.parts[part]][i + 1];
                    ++at;
                }
            }
            for (Id vertex : vertices) {
                const auto &v = backbone.nodes[vertex];
                if (v.output == none) continue;
                const size_t lo = std::lower_bound(ranks.begin(), ranks.end(), v.lo) - ranks.begin();
                const size_t mid = std::lower_bound(ranks.begin(), ranks.end(),
                    branches[v.output].left_hi) - ranks.begin();
                const size_t hi = std::lower_bound(ranks.begin(), ranks.end(), v.hi) - ranks.begin();
                uint64_t a[2], b[2];
                for (int c = 0; c < 2; ++c) {
                    a[c] = prefix[c][mid] - prefix[c][lo];
                    b[c] = prefix[c][hi] - prefix[c][mid];
                }
                const Score across = Score(a[0]) * b[0] + Score(a[1]) * b[1];
                if (across) plan->bases.push_back({v.output, narrow(across)});
                for (Id c = 0; c < 2; ++c) {
                    const Score remove = Score(a[c]) * b[c];
                    const Score left = Score(a[c]) * b[1 - c], right = Score(b[c]) * a[1 - c];
                    if (remove || left || right)
                        pending.push_back({index.parts[part] + c,
                            {v.output, narrow(remove), narrow(left), narrow(right)}});
                }
                ++plan->virtual_forks;
            }
            flush_rows();
            plan->part_offsets.push_back(plan->bases.size());
            quota();
            begin = end;
            continue;
        }
        if (plan->bytes() + members.capacity() * sizeof(Member) +
            pending.capacity() * sizeof(Pending) * 2 +
            (end - begin) * size_t(96) > cap)
            throw std::length_error("sparse polytomy workspace exceeds host plan quota");
        std::vector<Id> parents(vertices.size(), none), stack;
        for (Id i = 0; i < vertices.size(); ++i) {
            const auto &v = backbone.nodes[vertices[i]];
            while (!stack.empty() && backbone.nodes[vertices[stack.back()]].hi <= v.lo)
                stack.pop_back();
            if (!stack.empty()) parents[i] = stack.back();
            stack.push_back(i);
        }
        using Histogram = std::unordered_map<Id, uint32_t>;
        std::vector<Histogram> live(vertices.size());
        std::vector<uint64_t> totals(vertices.size(), 0);
        std::vector<Id> first(vertices.size(), none);
        size_t member = begin;
        for (Id i = 0; i < vertices.size(); ++i) {
            const auto &v = backbone.nodes[vertices[i]];
            if (v.output == none) {
                while (member < end && members[member].rank < v.lo) ++member;
                while (member < end && members[member].rank == v.lo) {
                    ++live[i][members[member++].child];
                    ++totals[i];
                }
            }
        }
        for (size_t ii = vertices.size(); ii--;) {
            const Id i = static_cast<Id>(ii), parent = parents[i];
            if (parent == none) continue;
            if (first[parent] == none) { first[parent] = i; continue; }
            // Reverse DFS sees the right child first. Merge the two disjoint
            // virtual sides with distinct-species counts inside each gene child.
            Id left = i, right = first[parent];
            auto &a = live[left], &b = live[right];
            const uint64_t A = totals[left], B = totals[right];
            const Id output = backbone.nodes[vertices[parent]].output;
            Score across = 0;
            for (const auto &item : a) {
                auto found = b.find(item.first);
                const uint64_t av = item.second, bv = found == b.end() ? 0 : found->second;
                const Score remove = Score(av) * bv;
                across += remove;
                const Score ls = Score(av) * (B - bv), rs = Score(bv) * (A - av);
                if (remove || ls || rs)
                    pending.push_back({item.first, {output, narrow(remove), narrow(ls), narrow(rs)}});
            }
            for (const auto &item : b)
                if (!a.count(item.first) && item.second && A)
                    pending.push_back({item.first, {output, 0, 0, narrow(Score(item.second) * A)}});
            if (across) plan->bases.push_back({output, narrow(across)});
            ++plan->virtual_forks;
            if (a.size() < b.size()) a.swap(b);
            for (const auto &item : b) a[item.first] += item.second;
            live[parent] = std::move(a);
            Histogram().swap(b);
            totals[parent] = A + B;
            quota();
        }
        flush_rows();
        plan->part_offsets.push_back(plan->bases.size());
        begin = end;
    }
    std::vector<Member>().swap(members);
    // Each partition's temporary rows have already been released. Child IDs
    // are contiguous by original partition, so no global row sort/copy exists.
    if (!plan->child_ids.empty()) plan->child_offsets.push_back(plan->details.size());
    std::vector<Pending>().swap(pending);
    const size_t lookup_bytes = (index.frequency.size() + index.part_of_child.size()) * sizeof(Id);
    // O(1) query packing on moderate inputs, with a strict admission cap.
    // Large forests retain sparse binary lookup instead of new global arrays.
    if (lookup_bytes <= (size_t(32) << 20) && plan->bytes() + lookup_bytes <= cap) {
        plan->part_lookup.assign(index.frequency.size(), none);
        plan->child_lookup.assign(index.part_of_child.size(), none);
        for (Id i = 0; i < plan->part_ids.size(); ++i) plan->part_lookup[plan->part_ids[i]] = i;
        for (Id i = 0; i < plan->child_ids.size(); ++i) plan->child_lookup[plan->child_ids[i]] = i;
    }
    return plan;
}
} // namespace sparse_placement_detail

inline std::shared_ptr<const SparsePlacementPlan> make_sparse_placement_plan(
    const PlacementIndexView &index, const std::vector<Id> &selected,
    const std::vector<PlacementBranch> &branches, size_t cap = size_t(256) << 20) {
    size_t degree = 0;
    for (size_t p = 1; p < index.parts.size(); ++p)
        degree = std::max(degree, size_t(index.parts[p] - index.parts[p - 1]));
    const Score bound = Score(degree) * selected.size() * selected.size();
    if (bound <= UINT32_MAX)
        return sparse_placement_detail::build<uint32_t>(index, selected, branches, cap);
    if (bound <= UINT64_MAX)
        return sparse_placement_detail::build<uint64_t>(index, selected, branches, cap);
    throw std::length_error("sparse placement coefficients need wider than 64 bits");
}
} // namespace stelar
