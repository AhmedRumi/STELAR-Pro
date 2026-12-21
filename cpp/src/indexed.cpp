#include "stelar/core.hpp"
#include <numeric>
#include <unordered_set>

namespace stelar {
namespace {
uint64_t mix_indexed(uint64_t value) {
    value ^= value >> 30;
    value *= 0xBF58476D1CE4E5B9ULL;
    value ^= value >> 27;
    value *= 0x94D049BB133111EBULL;
    return value ^ (value >> 31);
}
uint64_t taxon_hash(Id taxon, size_t seed) {
    uint64_t base = mix_indexed(0xDEADBEEFCAFEULL + seed * 0x9E3779B97F4A7C15ULL);
    uint64_t result = mix_indexed(uint64_t(taxon) + base);
    return result ? result : 1;
}
void add_taxon(SetFingerprint &hash, Id taxon) {
    ++hash.count;
    for (size_t seed = 0; seed < 2; ++seed) {
        uint64_t value = taxon_hash(taxon, seed);
        hash.sums[seed] += value;
        hash.xors[seed] ^= value;
    }
}
bool equal_hash(const SetFingerprint &a, const SetFingerprint &b) {
    return a.count == b.count && a.sums == b.sums && a.xors == b.xors;
}
uint64_t bucket_hash(const SetFingerprint &hash) {
    return mix_indexed(hash.sums[0] ^ mix_indexed(hash.xors[0]) ^
                       mix_indexed(hash.sums[1]) ^ hash.xors[1] ^ hash.count);
}
bool occurrence_row(const IndexedTree &tree, Id taxon,
               std::vector<Id>::const_iterator &begin,
               std::vector<Id>::const_iterator &end) {
    auto found = std::lower_bound(tree.taxa.begin(), tree.taxa.end(), taxon);
    if (found == tree.taxa.end() || *found != taxon)
        return false;
    size_t row = found - tree.taxa.begin();
    begin = tree.positions.begin() + tree.offsets[row];
    end = tree.positions.begin() + tree.offsets[row + 1];
    return true;
}
struct SpanView {
    const RangeSpan *data;
    size_t count;
    const RangeSpan *begin() const { return data; }
    const RangeSpan *end() const { return count ? data + count : data; }
    size_t size() const { return count; }
    bool empty() const { return !count; }
    const RangeSpan &front() const { return *data; }
    const RangeSpan &back() const { return data[count - 1]; }
};
bool in_spans(const IndexedTree &tree, SpanView spans,
              bool complement, Id taxon) {
    std::vector<Id>::const_iterator begin, end;
    if (!occurrence_row(tree, taxon, begin, end))
        return false;
    if (!complement) {
        for (const auto &span : spans) {
            auto found = std::lower_bound(begin, end, span.lo);
            if (found != end && *found < span.hi)
                return true;
        }
        return false;
    }
    uint32_t lo = 0;
    for (const auto &span : spans) {
        auto found = std::lower_bound(begin, end, lo);
        if (found != end && *found < span.lo)
            return true;
        lo = span.hi;
    }
    auto found = std::lower_bound(begin, end, lo);
    return found != end;
}
bool contains_range(const SetPool &pool, Id set, Id taxon) {
    const IndexedRange &range = pool.range_records[set];
    const IndexedTree &tree = *pool.indexed_trees[range.tree];
    if (!range.range_count)
        return tree.contains(taxon, range.lo, range.hi, range.complement);
    std::vector<Id>::const_iterator begin, end;
    if (!occurrence_row(tree, taxon, begin, end))
        return false;
    uint32_t lo = 0;
    for (size_t i = 0; i < range.range_count; ++i) {
        const RangeSpan &span = pool.ranges[range.range_offset + i];
        uint32_t start = range.complement ? lo : span.lo;
        uint32_t finish = range.complement ? span.lo : span.hi;
        auto found = std::lower_bound(begin, end, start);
        if (found != end && *found < finish)
            return true;
        lo = span.hi;
    }
    return range.complement && std::lower_bound(begin, end, lo) != end;
}
template <class Function>
void visit_indexed(const SetPool &pool, Id id, const Function &function) {
    const IndexedRange &range = pool.range_records[id];
    const IndexedTree &tree = *pool.indexed_trees[range.tree];
    if (!range.range_count && !range.complement) {
        // Exact first-copy test equivalent to a lower_bound in the taxon's
        // occurrence row, precomputed once for the shared source ordering.
        for (uint32_t position = range.lo; position < range.hi; ++position) {
            Id previous = tree.previous[position];
            if (previous == none || previous < range.lo)
                function(tree.leaves[position]);
        }
    } else {
        // Rare complement/multi-range path: iterate sparse observed species,
        // avoiding a visited/global-sized array and counting each species once.
        for (Id taxon : tree.taxa)
            if (contains_range(pool, id, taxon))
                function(taxon);
    }
}
uint64_t scan_cost(const SetPool &pool, Id set) {
    const auto &range = pool.range_records[set];
    return !range.range_count && !range.complement
               ? range.hi - range.lo
               : pool.indexed_trees[range.tree]->taxa.size();
}
class Counts {
    std::vector<Id> keys_;
    std::vector<uint32_t> values_;
    size_t count_ = 0;
    void rehash(size_t capacity) {
        std::vector<Id> keys(capacity, none);
        std::vector<uint32_t> values(capacity, 0);
        for (size_t i = 0; i < keys_.size(); ++i)
            if (keys_[i] != none) {
                size_t slot = mix_indexed(keys_[i]) & (capacity - 1);
                while (keys[slot] != none)
                    slot = (slot + 1) & (capacity - 1);
                keys[slot] = keys_[i];
                values[slot] = values_[i];
            }
        keys_.swap(keys);
        values_.swap(values);
    }
  public:
    size_t size() const { return count_; }
    uint32_t add(Id taxon, uint32_t amount) {
        if (taxon == none)
            throw std::invalid_argument("Invalid species ID in occurrence bag");
        if (keys_.empty() || (count_ + 1) * 10 > keys_.size() * 7)
            rehash(keys_.empty() ? 4 : keys_.size() * 2);
        size_t slot = mix_indexed(taxon) & (keys_.size() - 1);
        while (keys_[slot] != none && keys_[slot] != taxon)
            slot = (slot + 1) & (keys_.size() - 1);
        uint32_t previous = values_[slot];
        if (amount > UINT32_MAX - previous)
            throw std::overflow_error("Gene occurrence count exceeds uint32");
        if (keys_[slot] == none) {
            keys_[slot] = taxon;
            ++count_;
        }
        values_[slot] += amount;
        return previous;
    }
    uint32_t get(Id taxon) const {
        if (keys_.empty())
            return 0;
        size_t slot = mix_indexed(taxon) & (keys_.size() - 1);
        while (keys_[slot] != none) {
            if (keys_[slot] == taxon)
                return values_[slot];
            slot = (slot + 1) & (keys_.size() - 1);
        }
        return 0;
    }
    template <class Function> void each(const Function &function) const {
        for (size_t slot = 0; slot < keys_.size(); ++slot)
            if (keys_[slot] != none)
                function(keys_[slot], values_[slot]);
    }
};
struct Bag {
    Counts counts;
    SetFingerprint hash;
    uint32_t complete = 0;
    void add(Id taxon, uint32_t copies, const Counts &totals) {
        uint32_t previous = counts.add(taxon, copies);
        uint32_t merged = previous + copies;
        if (!previous)
            add_taxon(hash, taxon);
        uint32_t total = totals.get(taxon);
        if (merged > total)
            throw std::logic_error("Subtree occurrence count exceeds tree count");
        if (previous < total && merged == total)
            ++complete;
    }
};
std::unique_ptr<Bag> merge_bags(std::unique_ptr<Bag> first, std::unique_ptr<Bag> second,
                                const Counts &totals) {
    if (first->counts.size() < second->counts.size())
        first.swap(second);
    second->counts.each([&](Id taxon, uint32_t copies) { first->add(taxon, copies, totals); });
    return first;
}
struct TreeBags {
    Counts totals;
    std::vector<std::unique_ptr<Bag>> live;
    std::shared_ptr<const IndexedTree> index;
    explicit TreeBags(const Tree &tree)
        : TreeBags(tree, std::make_shared<IndexedTree>(tree.leaves)) {}
    TreeBags(const Tree &tree, std::shared_ptr<const IndexedTree> shared)
        : live(tree.nodes.size()), index(std::move(shared)) {
        for (Id taxon : tree.leaves)
            totals.add(taxon, 1);
    }
    std::unique_ptr<Bag> merge(const Tree &tree, Id node,
                                const std::vector<Id> &children) {
        if (children.empty()) {
            auto result = std::make_unique<Bag>();
            result->add(tree.nodes[node].taxon, 1, totals);
            return result;
        }
        auto result = std::move(live[children.front()]);
        for (size_t i = 1; i < children.size(); ++i)
            result = merge_bags(std::move(result), std::move(live[children[i]]), totals);
        return result;
    }
};
// The memory for one window of prepared trees beyond one tree per worker: a
// sixteenth of the free memory, or 256 MiB where that cannot be read.
size_t window_budget() {
    const size_t available = available_memory_bytes();
    return available ? available / 16 : size_t(256) << 20;
}
// The fingerprint of each node's species set, by node. Where every leaf is a
// different species, a node's set is the disjoint union of its children's,
// so their fingerprints add up (counts and sums add, xors combine). Repeated
// species go through the occurrence bags, which count each species once.
std::vector<SetFingerprint> node_fingerprints(const Tree &tree,
                                              const std::shared_ptr<const IndexedTree> &index) {
    std::vector<SetFingerprint> hashes(tree.nodes.size());
    if (index->taxa.size() == tree.leaves.size()) {
        for (Id id : tree.postorder()) {
            const Node &node = tree.nodes[id];
            SetFingerprint &hash = hashes[id];
            if (node.child == none)
                add_taxon(hash, node.taxon);
            for (Id child = node.child; child != none; child = tree.nodes[child].next) {
                const SetFingerprint &part = hashes[child];
                hash.count += part.count;
                for (size_t seed = 0; seed < 2; ++seed) {
                    hash.sums[seed] += part.sums[seed];
                    hash.xors[seed] ^= part.xors[seed];
                }
            }
        }
        return hashes;
    }
    TreeBags bags(tree, index);
    for (Id id : tree.postorder()) {
        auto bag = bags.merge(tree, id, tree.children(id));
        hashes[id] = bag->hash;
        bags.live[id] = std::move(bag);
    }
    return hashes;
}
} // namespace

IndexedTree::IndexedTree(std::vector<Id> ordering) : leaves(std::move(ordering)) {
    if (leaves.size() > UINT32_MAX)
        throw std::length_error("Indexed tree has too many leaf occurrences");
    std::vector<std::pair<Id, Id>> sorted;
    sorted.reserve(leaves.size());
    for (size_t position = 0; position < leaves.size(); ++position) {
        if (leaves[position] == none)
            throw std::invalid_argument("Invalid indexed tree species");
        sorted.emplace_back(leaves[position], static_cast<Id>(position));
    }
    std::sort(sorted.begin(), sorted.end());
    positions.reserve(sorted.size());
    previous.assign(leaves.size(), none);
    for (const auto &entry : sorted) {
        if (taxa.empty() || taxa.back() != entry.first) {
            taxa.push_back(entry.first);
            offsets.push_back(static_cast<Id>(positions.size()));
        } else
            previous[entry.second] = positions.back();
        positions.push_back(entry.second);
    }
    offsets.push_back(static_cast<Id>(positions.size()));
}
bool IndexedTree::contains(Id taxon, uint32_t lo, uint32_t hi, bool complement) const {
    std::vector<Id>::const_iterator begin, end;
    if (!occurrence_row(*this, taxon, begin, end))
        return false;
    if (complement)
        return *begin < lo || *(end - 1) >= hi;
    auto found = std::lower_bound(begin, end, lo);
    return found != end && *found < hi;
}
SetFingerprint indexed_fingerprint(const std::vector<Id> &raw) {
    std::vector<Id> taxa = raw;
    std::sort(taxa.begin(), taxa.end());
    taxa.erase(std::unique(taxa.begin(), taxa.end()), taxa.end());
    SetFingerprint hash;
    for (Id taxon : taxa)
        add_taxon(hash, taxon);
    return hash;
}
void SetPool::indexed_rehash(size_t capacity) {
    std::vector<Id> fresh(capacity, none);
    for (Id id = 0; id < records.size(); ++id) {
        size_t slot = bucket_hash(fingerprints[id]) & (capacity - 1);
        while (fresh[slot] != none)
            slot = (slot + 1) & (capacity - 1);
        fresh[slot] = id;
    }
    slots.swap(fresh);
}
bool SetPool::equal_indexed(Id id, const IndexedTree &tree,
                            const RangeSpan *raw, size_t count, bool complement) const {
    SpanView spans{raw, count};
    bool equal = true;
    visit_indexed(*this, id, [&](Id taxon) {
        if (equal && !in_spans(tree, spans, complement, taxon))
            equal = false;
    });
    return equal; // Equal distinct counts are checked by the caller.
}
Id SetPool::intern_indexed(const std::shared_ptr<const IndexedTree> &tree,
                           const RangeSpan *raw, size_t count, bool complement,
                           const SetFingerprint &hash) {
    if (frozen_)
        throw std::logic_error("Cannot intern species sets after freeze");
    SpanView spans{raw, count};
    if (!indexed())
        throw std::invalid_argument("Range interning needs intersection I2");
    if (!tree)
        throw std::invalid_argument("Null indexed source tree");
    uint32_t previous = 0;
    for (const auto &span : spans) {
        if (span.lo < previous || span.lo > span.hi || span.hi > tree->leaves.size())
            throw std::invalid_argument("Range descriptors must be sorted, disjoint and in bounds");
        previous = span.hi;
    }
    if (slots.empty() || (records.size() + 1) * 10 > slots.size() * 7)
        indexed_rehash(slots.empty() ? 16 : slots.size() * 2);
    size_t slot = bucket_hash(hash) & (slots.size() - 1);
    while (slots[slot] != none) {
        Id id = slots[slot];
        if (equal_hash(fingerprints[id], hash) &&
            equal_indexed(id, *tree, spans.data, spans.count, complement))
            return id;
        slot = (slot + 1) & (slots.size() - 1);
    }
    if (records.size() >= none || indexed_trees.size() >= none || ranges.size() >= none)
        throw std::length_error("Too many indexed sets, source trees or ranges");
    Id tree_id;
    auto found = indexed_tree_ids.find(tree.get());
    if (found == indexed_tree_ids.end()) {
        tree_id = static_cast<Id>(indexed_trees.size());
        indexed_trees.push_back(tree);
        indexed_tree_ids.emplace(tree.get(), tree_id);
    } else
        tree_id = found->second;
    IndexedRange range{tree_id, 0, 0, hash.count, 0, 0, uint32_t(complement)};
    if (spans.size() == 1) {
        range.lo = spans.front().lo;
        range.hi = spans.front().hi;
    } else {
        if (spans.size() > UINT32_MAX - ranges.size())
            throw std::length_error("Too many indexed range spans");
        range.range_offset = static_cast<uint32_t>(ranges.size());
        range.range_count = static_cast<uint32_t>(spans.size());
        range.lo = spans.empty() ? 0 : spans.front().lo;
        range.hi = spans.empty() ? 0 : spans.back().hi;
        ranges.insert(ranges.end(), spans.begin(), spans.end());
        // Empty positive set uses the scalar empty range.
    }
    Id id = static_cast<Id>(records.size());
    records.push_back({id, 0, hash.count});
    range_records.push_back(range);
    fingerprints.push_back(hash);
    slots[slot] = id;
    return id;
}
Id SetPool::intern_range(const std::shared_ptr<const IndexedTree> &tree, uint32_t lo,
                         uint32_t hi, bool complement, const SetFingerprint &hash) {
    const RangeSpan span{lo, hi};
    return intern_indexed(tree, &span, 1, complement, hash);
}
Id SetPool::find_range(const IndexedTree &tree, uint32_t lo, uint32_t hi,
                       const SetFingerprint &hash) const {
    if (frozen_)
        throw std::logic_error("Set lookup table was released by freeze");
    if (!indexed())
        throw std::invalid_argument("Range lookup needs intersection I2");
    if (slots.empty())
        return none;
    const RangeSpan span{lo, hi};
    size_t slot = bucket_hash(hash) & (slots.size() - 1);
    while (slots[slot] != none) {
        Id id = slots[slot];
        if (equal_hash(fingerprints[id], hash) && equal_indexed(id, tree, &span, 1, false))
            return id;
        slot = (slot + 1) & (slots.size() - 1);
    }
    return none;
}
Id SetPool::only_with(const SetFingerprint &hash) const {
    if (frozen_)
        throw std::logic_error("Set lookup table was released by freeze");
    if (!indexed())
        throw std::invalid_argument("Fingerprint lookup needs intersection I2");
    if (slots.empty())
        return none;
    // Equal fingerprints share a home slot, and nothing is ever removed, so
    // every set with this fingerprint lies before the next empty slot.
    Id found = none;
    for (size_t slot = bucket_hash(hash) & (slots.size() - 1); slots[slot] != none;
         slot = (slot + 1) & (slots.size() - 1))
        if (equal_hash(fingerprints[slots[slot]], hash)) {
            if (found != none)
                return none;
            found = slots[slot];
        }
    return found;
}
Id SetPool::intern_ranges(const std::shared_ptr<const IndexedTree> &tree,
                          const std::vector<RangeSpan> &spans, bool complement,
                          const SetFingerprint &hash) {
    return intern_indexed(tree, spans.data(), spans.size(), complement, hash);
}
Id SetPool::find_indexed_members(const std::vector<Id> &taxa) const {
    if (frozen_)
        throw std::logic_error("Set lookup table was released by freeze");
    if (slots.empty())
        return none;
    SetFingerprint hash = indexed_fingerprint(taxa);
    size_t slot = bucket_hash(hash) & (slots.size() - 1);
    while (slots[slot] != none) {
        Id id = slots[slot];
        if (equal_hash(fingerprints[id], hash) && member_ids(id) == taxa)
            return id;
        slot = (slot + 1) & (slots.size() - 1);
    }
    return none;
}
std::vector<Id> SetPool::member_ids(Id id) const {
    if (!indexed())
        return members(bits(id));
    std::vector<Id> result;
    result.reserve(count(id));
    visit_indexed(*this, id, [&](Id taxon) { result.push_back(taxon); });
    std::sort(result.begin(), result.end());
    return result;
}
bool SetPool::contains(Id id, Id taxon) const {
    if (indexed())
        return contains_range(*this, id, taxon);
    const Record &record = records.at(id);
    return taxon / 64 < record.words &&
           ((arena[record.offset + taxon / 64] >> (taxon % 64)) & 1);
}
uint64_t SetPool::first_hash(Id id) const {
    if (frozen_)
        throw std::logic_error("Construction fingerprints were released by freeze");
    if (indexed())
        return fingerprints.at(id).sums[0];
    uint64_t hash = 0;
    for (Id taxon : member_ids(id))
        hash += taxon_hash(taxon, 0);
    return hash;
}
Id SetPool::find_difference(Id parent, Id child) const {
    if (frozen_)
        throw std::logic_error("Set lookup table was released by freeze");
    if (!indexed())
        return find(set_difference(bits(parent), bits(child)));
    if (count(child) > count(parent) || slots.empty())
        return none;
    SetFingerprint hash = fingerprints[parent];
    const SetFingerprint &remove = fingerprints[child];
    hash.count -= remove.count;
    for (size_t seed = 0; seed < 2; ++seed) {
        hash.sums[seed] -= remove.sums[seed];
        hash.xors[seed] ^= remove.xors[seed];
    }
    size_t slot = bucket_hash(hash) & (slots.size() - 1);
    while (slots[slot] != none) {
        Id candidate = slots[slot];
        if (equal_hash(fingerprints[candidate], hash) &&
            intersect(child, *this, parent) == count(child) &&
            intersect(candidate, *this, parent) == count(candidate) &&
            intersect(candidate, *this, child) == 0)
            return candidate;
        slot = (slot + 1) & (slots.size() - 1);
    }
    return none;
}
uint32_t indexed_intersection(const SetPool &first, Id a, const SetPool &second, Id b) {
    uint32_t result = 0;
    if (first.indexed() && second.indexed()) {
        if (scan_cost(second, b) < scan_cost(first, a))
            return indexed_intersection(second, b, first, a);
        visit_indexed(first, a, [&](Id taxon) { result += second.contains(b, taxon); });
    } else if (first.indexed())
        visit_indexed(first, a, [&](Id taxon) { result += second.contains(b, taxon); });
    else
        visit_indexed(second, b, [&](Id taxon) { result += first.contains(a, taxon); });
    return result;
}

void indexed_add_tree(CandidateSpace &space, const Tree &tree, bool original) {
    TreeBags bags(tree);
    for (Id id : tree.postorder()) {
        const Node &node = tree.nodes[id];
        auto children = tree.children(id);
        std::vector<SetFingerprint> hashes;
        hashes.reserve(children.size());
        for (Id child : children)
            hashes.push_back(bags.live[child]->hash);
        auto bag = bags.merge(tree, id, children);
        bool admitted = children.empty() || !original || node.event == SPECIATION;
        auto add = [&](Id node_id, const SetFingerprint &hash, bool candidate = true) {
            const Node &source = tree.nodes[node_id];
            Id set = space.sets.intern_range(bags.index, source.lo, source.hi, false, hash);
            space.eligible.resize(space.sets.records.size(), false);
            if (candidate && set != space.root && hash.count)
                space.eligible[set] = true;
            return set;
        };
        if (admitted) {
            Id parent = add(id, bag->hash, id != tree.root || tree.leaves.size() < space.taxa);
            if (children.size() == 2) {
                Id left = add(children[0], hashes[0]), right = add(children[1], hashes[1]);
                space.add_split(parent, left, right);
            } else if (children.size() > 2) {
                for (size_t at = 0; at < children.size(); ++at)
                    if (tree.nodes[children[at]].child != none &&
                        tree.nodes[children[at]].event != SPECIATION)
                        add(children[at], hashes[at]);
            }
        }
        bags.live[id] = std::move(bag);
    }
}
void indexed_add_trees(CandidateSpace &space, const std::vector<Tree> &trees, bool original,
                        int threads, size_t begin, size_t end) {
    if (space.sets.frozen())
        throw std::logic_error("Cannot add candidate trees after freeze");
    end = std::min(end, trees.size());
    if (begin > end)
        throw std::out_of_range("Indexed candidate tree window is out of bounds");
    struct PreparedChild {
        uint32_t lo, hi;
        SetFingerprint hash;
        Id entry = none; // a child entry's own node entry in its tree, if it has one
    };
    struct PreparedNode {
        PreparedChild parent;
        size_t offset;
        uint32_t children;
        bool candidate, split;
    };
    struct PreparedTree {
        std::shared_ptr<const IndexedTree> index;
        std::vector<PreparedNode> nodes;
        std::vector<PreparedChild> children;
        // The set of each node and child entry in the pool as it stood
        // before this window, or none where it was not there yet.
        std::vector<Id> node_sets, child_sets;
        // What is left for the serial pass: for a node, 1 when its own entry
        // needs it and 2 when its split may be new; for a child entry, 1.
        std::vector<uint8_t> node_pending, child_pending;
    };
    auto prepare = [&](const Tree &tree) {
        PreparedTree result;
        result.index = std::make_shared<IndexedTree>(tree.leaves);
        const auto hashes = node_fingerprints(tree, result.index);
        std::vector<Id> entry_of(tree.nodes.size(), none);
        for (Id id : tree.postorder()) {
            const auto &node = tree.nodes[id];
            if (node.child == none || !original || node.event == SPECIATION) {
                size_t degree = 0;
                for (Id child = node.child; child != none; child = tree.nodes[child].next)
                    ++degree;
                PreparedNode entry{{node.lo, node.hi, hashes[id]}, result.children.size(), 0,
                                   id != tree.root || tree.leaves.size() < space.taxa,
                                   degree == 2};
                if (entry.split || degree > 2)
                    for (Id at = node.child; at != none; at = tree.nodes[at].next) {
                        const auto &child = tree.nodes[at];
                        if (entry.split || (child.child != none && child.event != SPECIATION)) {
                            result.children.push_back({child.lo, child.hi, hashes[at], entry_of[at]});
                            ++entry.children;
                        }
                    }
                entry_of[id] = static_cast<Id>(result.nodes.size());
                result.nodes.push_back(entry);
            }
        }
        return result;
    };
    // Looks every set up in the pool, which no one changes while the window
    // is prepared. intern_range returns a set that is already there without
    // changing the pool, so only the misses need the serial pass below, and
    // they are interned in tree order: every identifier is the serial one.
    // An entry whose set is there and needs no eligibility mark, and a split
    // that add_split would leave as it is, change nothing when they come again
    // (eligibility and splits are only ever added), so the serial pass skips
    // them.
    // A node's entries come after its children's (postorder), and a child
    // entry has the set of the child's own entry. A binary node whose sides
    // already form a split has their union as its set, which is then in the
    // pool: when one set alone has its fingerprint, that is the set, with no
    // member comparison (one per member, at every depth).
    auto resolve = [&](PreparedTree &tree) {
        const SetPool &pool = space.sets;
        auto settled = [&](Id set, const PreparedChild &source, bool candidate) {
            return set != none && (!candidate || set == space.root || !source.hash.count ||
                                   (set < space.eligible.size() && space.eligible[set]));
        };
        tree.child_sets.resize(tree.children.size());
        tree.child_pending.resize(tree.children.size());
        tree.node_sets.resize(tree.nodes.size());
        tree.node_pending.resize(tree.nodes.size());
        for (size_t k = 0; k < tree.nodes.size(); ++k) {
            const PreparedNode &node = tree.nodes[k];
            for (size_t at = node.offset; at < node.offset + node.children; ++at) {
                const PreparedChild &c = tree.children[at];
                tree.child_sets[at] = c.entry != none ? tree.node_sets[c.entry]
                                                      : pool.find_range(*tree.index, c.lo, c.hi, c.hash);
                tree.child_pending[at] = !settled(tree.child_sets[at], c, true);
            }
            const Id left = node.split ? tree.child_sets[node.offset] : none,
                     right = node.split ? tree.child_sets[node.offset + 1] : none;
            Id set = left != none && right != none && space.has_split_sides(left, right)
                         ? pool.only_with(node.parent.hash) : none;
            if (set == none)
                set = pool.find_range(*tree.index, node.parent.lo, node.parent.hi, node.parent.hash);
            tree.node_sets[k] = set;
            uint8_t pending = !settled(set, node.parent, node.candidate);
            if (node.split && (set == none || left == none || right == none ||
                               !space.has_split(set, left, right)))
                pending |= 2;
            tree.node_pending[k] = pending;
        }
    };
    // Four trees per worker (at most 64), started largest first, so that few
    // workers wait for the window's last tree. Beyond one tree per worker, a
    // window stays within a sixteenth of the free memory (its descriptors,
    // lookups and indexes take about 150 bytes per node).
    const size_t workers = size_t(std::clamp(threads, 1, 64)),
                 widest = std::min<size_t>(4 * workers, 64),
                 window_bytes = window_budget();
    std::vector<size_t> largest_first;
    std::vector<Id> final_sets;
    for (size_t first = begin, count = 0; first < end; first += count) {
        size_t bytes = 0;
        for (count = 0; first + count < end && count < widest; ++count) {
            bytes += 160 * trees[first + count].nodes.size();
            if (count >= workers && bytes > window_bytes)
                break;
        }
        std::vector<PreparedTree> prepared(count);
        largest_first.resize(count);
        std::iota(largest_first.begin(), largest_first.end(), size_t(0));
        std::stable_sort(largest_first.begin(), largest_first.end(), [&](size_t x, size_t y) {
            return trees[first + x].nodes.size() > trees[first + y].nodes.size();
        });
        parallel_for(count, threads, [&](size_t k) {
            const size_t i = largest_first[k];
            prepared[i] = prepare(trees[first + i]);
            resolve(prepared[i]);
        });
        for (auto &tree : prepared) {
            auto add = [&](const PreparedChild &source, Id known, bool candidate = true) {
                Id set = known != none ? known
                                       : space.sets.intern_range(tree.index, source.lo, source.hi,
                                                                 false, source.hash);
                space.eligible.resize(space.sets.records.size(), false);
                if (candidate && set != space.root && source.hash.count)
                    space.eligible[set] = true;
                return set;
            };
            // The sets this pass gives each node entry. A set missing before the
            // window may have come in since: a child entry takes its node
            // entry's set, and a binary node whose sides now form a split takes
            // the only set with its fingerprint, as in resolve.
            final_sets.resize(tree.nodes.size());
            // Serial insertion sizes the flags to the pool at every entry; the
            // sets interned below do so too.
            if (!tree.nodes.empty())
                space.eligible.resize(space.sets.records.size(), false);
            auto child = [&](size_t at) {
                const PreparedChild &source = tree.children[at];
                if (!tree.child_pending[at])
                    return tree.child_sets[at];
                return add(source, tree.child_sets[at] != none || source.entry == none
                                       ? tree.child_sets[at] : final_sets[source.entry]);
            };
            auto side = [&](size_t at) {
                const Id entry = tree.children[at].entry;
                return entry != none ? final_sets[entry] : tree.child_sets[at];
            };
            for (size_t k = 0; k < tree.nodes.size(); ++k) {
                const auto &node = tree.nodes[k];
                const uint8_t pending = tree.node_pending[k];
                Id known = tree.node_sets[k];
                if (pending & 1 && known == none && node.split) {
                    const Id left = side(node.offset), right = side(node.offset + 1);
                    if (left != none && right != none && space.has_split_sides(left, right))
                        known = space.sets.only_with(node.parent.hash);
                }
                Id parent = pending & 1 ? add(node.parent, known, node.candidate) : known;
                final_sets[k] = parent;
                if (node.split) {
                    Id left = child(node.offset);
                    Id right = child(node.offset + 1);
                    if (pending & 2)
                        space.add_split(parent, left, right);
                } else
                    for (uint32_t at = 0; at < node.children; ++at)
                        child(node.offset + at);
            }
            // Candidate ranges keep only sources that supplied a novel clade;
            // the node descriptors and all redundant source indexes die here.
            tree = PreparedTree{};
        }
    }
}
Observations build_indexed_observations(const std::vector<Tree> &trees, int threads) {
    return build_indexed_observations(HeldGeneTrees(trees), threads);
}
Observations build_indexed_observations(const GeneTrees &trees, int threads) {
    Observations observed(Intersection::I2);
    std::unordered_map<uint64_t, std::vector<Id>> partitions;
    struct PreparedChild {
        uint32_t lo, hi;
        SetFingerprint hash;
    };
    struct PreparedFamily {
        std::shared_ptr<const IndexedTree> index;
        std::vector<PreparedChild> children;
        std::vector<uint32_t> degrees;
        // Lookups against the pool and partitions as they stood before this
        // window: the set of each child and the partition of each degree
        // entry, or none where it was not there yet.
        std::vector<Id> sets, known;
    };
    auto prepare = [](const Tree &tree) {
        PreparedFamily result;
        TreeBags bags(tree);
        result.index = bags.index;
        for (Id id : tree.postorder()) {
            const Node &node = tree.nodes[id];
            auto children = tree.children(id);
            std::vector<SetFingerprint> hashes;
            hashes.reserve(children.size());
            for (Id child : children)
                hashes.push_back(bags.live[child]->hash);
            auto bag = bags.merge(tree, id, children);
            if (node.event == SPECIATION && children.size() >= 2 &&
                !(children.size() > 2 && bag->complete == bags.totals.size())) {
                result.degrees.push_back(static_cast<uint32_t>(children.size()));
                for (size_t child = 0; child < children.size(); ++child) {
                    const Node &source = tree.nodes[children[child]];
                    result.children.push_back({source.lo, source.hi, hashes[child]});
                }
            }
            bags.live[id] = std::move(bag);
        }
        return result;
    };
    auto partition_key = [](const std::vector<Id> &sets) {
        uint64_t key = mix_indexed(sets.size());
        for (Id set : sets)
            key = mix_indexed(key ^ set);
        return key;
    };
    auto find_partition = [&](const std::vector<Id> &sets, uint64_t key) {
        auto found = partitions.find(key);
        if (found != partitions.end())
            for (Id candidate : found->second) {
                const auto &partition = observed.partitions[candidate];
                if (partition.children == sets.size() &&
                    std::equal(sets.begin(), sets.end(),
                               observed.child_sets.begin() + partition.offset))
                    return candidate;
            }
        return none;
    };
    // Every set and partition is interned once, so a lookup in the pool as
    // it stood before the window gives the identifier that serial interning
    // would return. The lookups (with their member comparisons) run per gene;
    // only the sets and partitions not there yet are interned serially, in
    // the original family/postorder/child order, so every identifier and the
    // old equal-score tie order are kept.
    auto resolve = [&](PreparedFamily &family) {
        family.sets.resize(family.children.size());
        for (size_t child = 0; child < family.children.size(); ++child) {
            const auto &source = family.children[child];
            family.sets[child] = observed.sets.find_range(*family.index, source.lo, source.hi, source.hash);
        }
        family.known.assign(family.degrees.size(), none);
        std::vector<Id> sets;
        size_t offset = 0;
        for (size_t at = 0; at < family.degrees.size(); offset += family.degrees[at++]) {
            sets.assign(family.sets.begin() + offset, family.sets.begin() + offset + family.degrees[at]);
            if (std::find(sets.begin(), sets.end(), none) != sets.end())
                continue;
            std::sort(sets.begin(), sets.end());
            family.known[at] = find_partition(sets, partition_key(sets));
        }
    };
    // Occurrence sorting and duplicate-aware small-to-large merging are
    // independent per gene, and so are the lookups. A window holds four
    // families per worker (at most 64), started largest first, so that few
    // workers wait for the window's last family; a larger window would leave
    // more of its sets to the serial interning below. Beyond one family per
    // worker (the smallest window), the families' prepared data, about 64
    // bytes per node, stays within a sixteenth of the free memory.
    const size_t workers = size_t(std::clamp(threads, 1, 64)),
                 widest = std::min<size_t>(4 * workers, 64),
                 window_bytes = window_budget();
    std::vector<size_t> largest_first;
    for (size_t begin = 0, count = 0; begin < trees.size(); begin += count) {
        size_t bytes = 0;
        for (count = 0; begin + count < trees.size() && count < widest; ++count) {
            bytes += 64 * trees.node_count(begin + count);
            if (count >= workers && bytes > window_bytes)
                break;
        }
        std::vector<PreparedFamily> prepared(count);
        largest_first.resize(count);
        std::iota(largest_first.begin(), largest_first.end(), size_t(0));
        std::stable_sort(largest_first.begin(), largest_first.end(), [&](size_t a, size_t b) {
            return trees.node_count(begin + a) > trees.node_count(begin + b);
        });
        parallel_for(count, threads, [&](size_t k) {
            const size_t i = largest_first[k];
            Tree scratch;
            prepared[i] = prepare(trees.get(begin + i, scratch));
            resolve(prepared[i]);
        });
        for (auto &family : prepared) {
            size_t offset = 0;
            for (size_t at = 0; at < family.degrees.size(); ++at) {
                const uint32_t degree = family.degrees[at];
                if (family.known[at] != none) {
                    auto &frequency = observed.partitions[family.known[at]].frequency;
                    if (frequency == UINT32_MAX)
                        throw std::overflow_error("Partition frequency exceeds uint32");
                    ++frequency;
                    offset += degree;
                    continue;
                }
                std::vector<Id> sets;
                sets.reserve(degree);
                for (uint32_t child = 0; child < degree; ++child, ++offset) {
                    const auto &source = family.children[offset];
                    sets.push_back(family.sets[offset] != none ? family.sets[offset]
                                   : observed.sets.intern_range(family.index, source.lo, source.hi,
                                                                false, source.hash));
                }
                std::sort(sets.begin(), sets.end());
                const uint64_t key = partition_key(sets);
                const Id known = find_partition(sets, key);
                if (known != none) {
                    auto &frequency = observed.partitions[known].frequency;
                    if (frequency == UINT32_MAX)
                        throw std::overflow_error("Partition frequency exceeds uint32");
                    ++frequency;
                } else {
                    if (observed.partitions.size() >= none)
                        throw std::length_error("Too many rooted partitions");
                    partitions[key].push_back(static_cast<Id>(observed.partitions.size()));
                    observed.partitions.push_back(
                        {observed.child_sets.size(), uint32_t(sets.size()), 1});
                    observed.child_sets.insert(observed.child_sets.end(), sets.begin(), sets.end());
                }
            }
            // Shared indexes survive only if a genuinely new canonical set
            // adopted this source; redundant family indexes are freed here.
            family = PreparedFamily{};
        }
    }
    return observed;
}
} // namespace stelar

