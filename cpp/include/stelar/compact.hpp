// Compact DISCO components: the components of decompose as flat arrays and
// their scopes as leaf intervals of the family trees, built straight from the
// family trees and checked against decompose.
#pragma once
#include "stelar/core.hpp"
#include <array>
#include <chrono>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <memory>
#include <numeric>
#include <sstream>

namespace stelar {
// The species of every family tree in leaf order (Tree::leaves), one after
// another: 4 bytes per gene leaf.
struct LeafSpecies {
    std::vector<uint64_t> offsets{0}; // leaf offset of family t; families + 1
    std::vector<Id> species;
    static std::shared_ptr<LeafSpecies> of(const std::vector<Tree> &genes) {
        auto out = std::make_shared<LeafSpecies>();
        out->offsets.reserve(genes.size() + 1);
        for (const Tree &gene : genes)
            out->offsets.push_back(out->offsets.back() + gene.leaves.size());
        out->species.resize(out->offsets.back());
        for (size_t t = 0; t < genes.size(); ++t)
            std::copy(genes[t].leaves.begin(), genes[t].leaves.end(),
                      out->species.begin() + long(out->offsets[t]));
        return out;
    }
};

// A DISCO component is binary and all its internal nodes are speciations:
// every duplication node of a family loses one child to a cut and is
// suppressed. It is stored as its species in leaf order and one bit per node
// in the order decompose creates the nodes (postorder; 1 = internal), about
// 4.5 bytes per leaf instead of a Tree. Its missing species (the species of
// its scope that it does not hold) are not stored either: the scope is the
// subtree of the duplication node where it was cut, or the whole family tree,
// and a subtree's leaves are contiguous in leaf order, so the scope is the
// leaf interval [lo, hi) of that node in its family tree. tree() rebuilds the
// exact Tree that decompose produced, without the `missing` mask.
struct CompactComponents {
    std::vector<uint64_t> leaf_off{0}; // per component + 1
    std::vector<Id> taxa;              // leaf order
    std::vector<uint64_t> shape;       // node bits; component c starts at bit 2 leaf_off[c] - c
    std::vector<uint32_t> scope_tree, scope_lo, scope_hi;
    std::shared_ptr<const LeafSpecies> positions; // species by family leaf position
    size_t size() const {
        return scope_tree.size();
    }
    size_t leaves(size_t c) const {
        return size_t(leaf_off[c + 1] - leaf_off[c]);
    }
    uint64_t bytes() const {
        return leaf_off.capacity() * 8 + taxa.capacity() * 4 + shape.capacity() * 8 +
               (scope_tree.capacity() + scope_lo.capacity() + scope_hi.capacity()) * 4;
    }
    const Tree &tree(size_t c, Tree &t) const {
        const uint64_t first = leaf_off[c], count = leaf_off[c + 1] - first;
        const uint64_t nodes = 2 * count - 1, bit = 2 * first - c;
        t.nodes.clear();
        t.leaves.clear();
        t.missing.clear();
        t.nodes.reserve(nodes);
        thread_local std::vector<Id> stack;
        thread_local std::vector<Id> pair(2);
        stack.clear();
        uint64_t k = first;
        for (uint64_t i = 0; i < nodes; ++i) {
            const uint64_t b = bit + i;
            if (!((shape[b >> 6] >> (b & 63)) & 1)) {
                stack.push_back(t.add_leaf(taxa[k++]));
                continue;
            }
            pair[1] = stack.back();
            stack.pop_back();
            pair[0] = stack.back();
            stack.pop_back();
            stack.push_back(t.add_internal(pair, SPECIATION));
        }
        t.root = stack.back();
        t.nodes[t.root].parent = none;
        t.index();
        t.scoped = true;
        return t;
    }
    // restrict_tree(tree(c), map) without building the component's tree: the
    // leaves whose species `map` keeps, renamed by it, and the nodes that still
    // join two non-empty sides, in postorder (the order restrict_tree's
    // compact() leaves them in), with the leaf ranges of index(). `missing` is
    // left empty.
    void restricted(size_t c, const std::vector<int> &map, Tree &t) const {
        const uint64_t first = leaf_off[c], count = leaf_off[c + 1] - first;
        const uint64_t nodes = 2 * count - 1, bit = 2 * first - c;
        t = Tree{};
        thread_local std::vector<Id> stack;
        stack.clear();
        uint64_t k = first;
        for (uint64_t i = 0; i < nodes; ++i) {
            const uint64_t b = bit + i;
            if (!((shape[b >> 6] >> (b & 63)) & 1)) {
                const Id taxon = taxa[k++];
                if (taxon < map.size() && map[taxon] >= 0) {
                    Node node;
                    node.taxon = Id(map[taxon]);
                    node.lo = uint32_t(t.leaves.size());
                    node.hi = node.lo + 1;
                    t.leaves.push_back(node.taxon);
                    stack.push_back(Id(t.nodes.size()));
                    t.nodes.push_back(node);
                } else
                    stack.push_back(none);
                continue;
            }
            const Id right = stack.back();
            stack.pop_back();
            const Id left = stack.back();
            if (left != none && right != none) {
                const Id id = Id(t.nodes.size());
                Node node;
                node.child = left;
                node.event = SPECIATION;
                node.lo = t.nodes[left].lo;
                node.hi = uint32_t(t.leaves.size());
                t.nodes.push_back(node);
                t.nodes[left].parent = id;
                t.nodes[left].next = right;
                t.nodes[right].parent = id;
                t.nodes[right].next = none;
                stack.back() = id;
            } else if (left == none)
                stack.back() = right; // the side that has leaves, or none
        }
        t.root = stack.back();
        t.scoped = true;
    }
    // Missing species of component c among `selected` (local ids by `map`):
    // the species of the scope interval that the component does not hold.
    void missing(size_t c, const std::vector<Id> &selected, const std::vector<int> &map,
                 Bits &out) const {
        out.clear();
        thread_local std::vector<uint32_t> mark;
        thread_local std::vector<Id> touched;
        thread_local uint32_t epoch = 0;
        if (mark.size() < selected.size())
            mark.assign(selected.size(), 0);
        if (++epoch == 0) {
            std::fill(mark.begin(), mark.end(), 0);
            epoch = 1;
        }
        touched.clear();
        const LeafSpecies &f = *positions;
        const uint64_t base = f.offsets[scope_tree[c]];
        for (uint64_t p = base + scope_lo[c]; p < base + scope_hi[c]; ++p) {
            const Id x = f.species[p];
            const int l = x < map.size() ? map[x] : -1;
            if (l >= 0 && mark[l] != epoch) {
                mark[l] = epoch;
                touched.push_back(Id(l));
            }
        }
        for (uint64_t k = leaf_off[c]; k < leaf_off[c + 1]; ++k) {
            const Id x = taxa[k];
            const int l = x < map.size() ? map[x] : -1;
            if (l >= 0)
                mark[l] = 0; // present
        }
        for (Id l : touched)
            if (mark[l] == epoch) {
                if (out.size() <= l / 64)
                    out.resize(l / 64 + 1, 0);
                out[l / 64] |= uint64_t(1) << (l % 64);
            }
    }
};

// The components of one family in decompose's order, replayed from its cuts:
// the cut at a duplication node u detaches the child with fewer distinct
// species (the right one on a tie), components are rooted at the detached
// children in postorder of u and then at the family root, and a component is
// kept when it has at least four leaves. Distinct-species counts are the leaf
// counts minus one at the LCA of every two consecutive copies of a species in
// leaf order (offline LCA with union-find).
struct FamilyComponents {
    std::vector<uint32_t> leaves; // per kept component
    std::vector<std::array<uint32_t, 2>> scopes;
    std::vector<Id> taxa;
    std::vector<uint64_t> bits; // node bits of the kept components, concatenated
    uint64_t nbits = 0;
    size_t cuts = 0, discarded = 0;
};

// With Scope::LINEAGE the scope of a component is the leaf interval of the
// detached child itself instead of the duplication node's.
inline void disco_family(const Tree &gene, FamilyComponents &out, std::vector<uint32_t> &stamp,
                         uint32_t &epoch, Scope scope = Scope::DUPLICATION) {
    out = FamilyComponents{};
    if (gene.root == none)
        return;
    if (!gene.binary())
        throw std::invalid_argument("DISCO requires binary rooted/tagged gene trees");
    const std::vector<Id> post = gene.postorder();
    const size_t N = gene.nodes.size();
    std::vector<Id> dsu(N), label(N);
    std::vector<int64_t> dist(N, 0);
    for (Id i = 0; i < N; ++i)
        dsu[i] = label[i] = i;
    auto find = [&](Id x) {
        while (dsu[x] != x) {
            dsu[x] = dsu[dsu[x]];
            x = dsu[x];
        }
        return x;
    };
    // the last copy of each species so far (by species id, this family's epoch)
    thread_local std::vector<Id> seen_node;
    thread_local std::vector<uint32_t> seen_epoch;
    thread_local uint32_t family_epoch = 0;
    if (++family_epoch == 0) {
        std::fill(seen_epoch.begin(), seen_epoch.end(), 0);
        family_epoch = 1;
    }
    for (Id v : post) {
        const Node &node = gene.nodes[v];
        if (node.child == none) {
            dist[v] = 1;
            const Id x = node.taxon;
            if (x >= seen_epoch.size()) {
                seen_epoch.resize(size_t(x) + 1, 0);
                seen_node.resize(size_t(x) + 1, none);
            }
            if (seen_epoch[x] == family_epoch)
                --dist[label[find(seen_node[x])]];
            seen_epoch[x] = family_epoch;
            seen_node[x] = v;
        }
        if (v != gene.root) {
            const Id a = find(v), b = find(node.parent);
            dsu[a] = b;
            label[b] = node.parent;
        }
    }
    std::vector<Id> detached(N, none), roots, scope_of;
    for (Id v : post) {
        const Node &node = gene.nodes[v];
        if (node.child == none)
            continue;
        const Id a = node.child, b = gene.nodes[a].next;
        dist[v] += dist[a] + dist[b];
        if (node.event == DUPLICATION) {
            detached[v] = dist[a] < dist[b] ? a : b;
            roots.push_back(detached[v]);
            scope_of.push_back(scope == Scope::LINEAGE ? detached[v] : v);
        }
    }
    roots.push_back(gene.root);
    scope_of.push_back(gene.root);
    out.cuts = roots.size() - 1;
    std::vector<std::pair<Id, bool>> todo;
    std::vector<uint8_t> local_bits;
    for (size_t r = 0; r < roots.size(); ++r) {
        // the component's nodes in decompose's creation order
        const size_t taxa_start = out.taxa.size();
        local_bits.clear();
        todo.assign(1, {roots[r], false});
        while (!todo.empty()) {
            const auto [u, done] = todo.back();
            todo.pop_back();
            const Node &node = gene.nodes[u];
            if (node.child == none) {
                out.taxa.push_back(node.taxon);
                local_bits.push_back(0);
                continue;
            }
            const Id a = node.child, b = gene.nodes[a].next;
            if (!done) {
                todo.push_back({u, true});
                if (b != detached[u])
                    todo.push_back({b, false});
                if (a != detached[u])
                    todo.push_back({a, false});
            } else if (a != detached[u] && b != detached[u])
                local_bits.push_back(1); // two kept children: an internal node
        }
        const size_t leaves = out.taxa.size() - taxa_start;
        if (leaves < 4) {
            ++out.discarded;
            out.taxa.resize(taxa_start);
            continue;
        }
        if (++epoch == 0) {
            std::fill(stamp.begin(), stamp.end(), 0);
            epoch = 1;
        }
        for (size_t i = taxa_start; i < out.taxa.size(); ++i) {
            const Id x = out.taxa[i];
            if (x >= stamp.size())
                stamp.resize(size_t(x) + 1, 0);
            if (stamp[x] == epoch)
                throw std::runtime_error("DISCO component still contains duplicate species");
            stamp[x] = epoch;
        }
        out.leaves.push_back(uint32_t(leaves));
        out.scopes.push_back({gene.nodes[scope_of[r]].lo, gene.nodes[scope_of[r]].hi});
        for (uint8_t bit : local_bits) {
            if ((out.nbits & 63) == 0)
                out.bits.push_back(0);
            if (bit)
                out.bits.back() |= uint64_t(1) << (out.nbits & 63);
            ++out.nbits;
        }
    }
}

struct CompactBuilder {
    CompactComponents out;
    Scope scope = Scope::DUPLICATION;
    const char *label = "S3";
    size_t cuts = 0, discarded = 0, leaves = 0, families = 0, checked = 0;
    double t_build = 0, t_append = 0, t_check = 0;
    static double since(std::chrono::steady_clock::time_point t) {
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - t).count();
    }
    // STELAR_DISCO_CHECK=1: every family is also decomposed by decompose and
    // compared component by component (tree and missing species); otherwise
    // only the first family of the run is.
    static bool check_all() {
        const char *v = std::getenv("STELAR_DISCO_CHECK");
        return v && *v && std::string(v) != "0";
    }

    // decompose's components of `part` against the compact ones from `base` on
    void check(const std::vector<Tree> &part, size_t base, size_t n, const Config &cfg) {
        Config quiet = cfg;
        quiet.quiet = true;
        DiscoResult d = decompose(part, n, scope, quiet);
        if (base + d.trees.size() > out.size())
            throw std::logic_error("compact DISCO components: fewer than decompose's");
        std::vector<Id> all(n);
        std::iota(all.begin(), all.end(), 0);
        std::vector<int> identity(n);
        std::iota(identity.begin(), identity.end(), 0);
        parallel_for(d.trees.size(), cfg.threads, [&](size_t c) {
            const Tree &t = d.trees[c];
            thread_local Tree rebuilt;
            out.tree(base + c, rebuilt);
            bool same = rebuilt.root == t.root && rebuilt.leaves == t.leaves &&
                        rebuilt.nodes.size() == t.nodes.size() && rebuilt.scoped == t.scoped;
            for (size_t i = 0; same && i < t.nodes.size(); ++i) {
                const Node &x = rebuilt.nodes[i], &y = t.nodes[i];
                same = x.parent == y.parent && x.child == y.child && x.next == y.next &&
                       x.taxon == y.taxon && x.lo == y.lo && x.hi == y.hi && x.event == y.event;
            }
            if (!same)
                throw std::logic_error("compact DISCO component differs from decompose's");
            Bits missing;
            out.missing(base + c, all, identity, missing);
            if (members(missing) != members(t.missing))
                throw std::logic_error("DISCO scope interval gives other missing species");
        });
    }

    // The families genes[from, from + count) in order; out.positions holds them.
    void add(const GeneTrees &genes, size_t from, size_t count, size_t n, const Config &cfg) {
        const size_t first_family = families;
        auto phase = std::chrono::steady_clock::now();
        std::vector<FamilyComponents> fam(count);
        std::vector<std::exception_ptr> error(count);
        // largest families first, so that a large family does not start last
        std::vector<size_t> order(count);
        std::iota(order.begin(), order.end(), size_t(0));
        std::stable_sort(order.begin(), order.end(), [&](size_t x, size_t y) {
            return genes.node_count(from + x) > genes.node_count(from + y);
        });
        parallel_for(count, cfg.threads, [&](size_t k) {
            const size_t i = order[k];
            thread_local std::vector<uint32_t> stamp;
            thread_local uint32_t epoch = 0;
            try {
                Tree scratch;
                disco_family(genes.get(from + i, scratch), fam[i], stamp, epoch, scope);
            } catch (...) {
                error[i] = std::current_exception();
            }
        });
        for (size_t i = 0; i < count; ++i)
            if (error[i])
                std::rethrow_exception(error[i]); // the first failing family in order
        t_build += since(phase);
        phase = std::chrono::steady_clock::now();
        const size_t base = out.size();
        // offsets, then taxa and node bits of each family copied in parallel
        std::vector<uint64_t> taxa_at(count + 1), bits_at(count + 1);
        taxa_at[0] = out.leaf_off.back();
        bits_at[0] = 2 * out.leaf_off.back() - out.size();
        for (size_t i = 0; i < count; ++i) {
            const FamilyComponents &f = fam[i];
            for (size_t c = 0; c < f.leaves.size(); ++c) {
                out.scope_tree.push_back(uint32_t(first_family + i));
                out.scope_lo.push_back(f.scopes[c][0]);
                out.scope_hi.push_back(f.scopes[c][1]);
                out.leaf_off.push_back(out.leaf_off.back() + f.leaves[c]);
            }
            taxa_at[i + 1] = taxa_at[i] + f.taxa.size();
            bits_at[i + 1] = bits_at[i] + f.nbits;
            cuts += f.cuts;
            discarded += f.discarded;
        }
        out.taxa.resize(taxa_at[count]);
        out.shape.resize((bits_at[count] + 63) / 64, 0);
        // words shared by two families are written after the parallel part
        std::vector<std::vector<std::pair<uint64_t, uint64_t>>> edge(count);
        parallel_for(count, cfg.threads, [&](size_t i) {
            const FamilyComponents &f = fam[i];
            std::copy(f.taxa.begin(), f.taxa.end(), out.taxa.begin() + long(taxa_at[i]));
            const uint64_t o = bits_at[i], first_word = o >> 6, last_word = (o + f.nbits + 63) >> 6;
            for (size_t w = 0; w < f.bits.size(); ++w) {
                const uint64_t word = f.bits[w], at = o + 64 * w;
                const uint64_t lo = word << (at & 63);
                const uint64_t hi = (at & 63) ? word >> (64 - (at & 63)) : 0;
                const uint64_t w0 = at >> 6, w1 = w0 + 1;
                auto put = [&](uint64_t wi, uint64_t value) {
                    if (!value)
                        return;
                    if (wi == first_word || wi + 1 >= last_word)
                        edge[i].push_back({wi, value});
                    else
                        out.shape[wi] |= value;
                };
                put(w0, lo);
                if (w1 < out.shape.size())
                    put(w1, hi);
            }
        });
        for (auto &list : edge)
            for (auto [wi, value] : list)
                out.shape[wi] |= value;
        for (size_t i = 0; i < count; ++i)
            leaves += fam[i].taxa.size();
        families += count;
        t_append += since(phase);
        phase = std::chrono::steady_clock::now();
        auto part = [&](size_t families) {
            std::vector<Tree> trees(families);
            for (size_t i = 0; i < families; ++i) {
                Tree scratch;
                const Tree &tree = genes.get(from + i, scratch);
                trees[i] = &tree == &scratch ? std::move(scratch) : tree;
            }
            return trees;
        };
        if (check_all()) {
            check(part(count), base, n, cfg);
            checked += count;
        } else if (first_family == 0 && count) {
            check(part(1), base, n, cfg);
            ++checked;
        }
        t_check += since(phase);
    }

    CompactComponents finish(const Config &cfg) {
        out.taxa.shrink_to_fit();
        out.shape.shrink_to_fit();
        log(cfg, "DISCO: " + std::to_string(families) + " families -> " +
                     std::to_string(out.size()) + " retained components; " + std::to_string(cuts) +
                     " duplication cuts; " + std::to_string(discarded) +
                     " components below four leaves discarded");
        std::ostringstream s;
        s << label << " DISCO components: " << leaves << " leaves in " << out.size()
          << " components, compact " << double(out.bytes()) / (1 << 20) << " MiB ("
          << (leaves ? double(out.bytes()) / double(leaves) : 0.0)
          << " bytes per component leaf; missing species read from scope intervals); built in "
          << t_build << " s, stored in " << t_append << " s; " << checked
          << " families checked against decompose (" << t_check
          << " s; STELAR_DISCO_CHECK=1 checks all)";
        log(cfg, s.str());
        return std::move(out);
    }
};

// decompose(genes, n, scope) as compact components, family batches in order.
// `positions` holds the families' species in leaf order.
inline CompactComponents compact_disco(const GeneTrees &genes,
                                       std::shared_ptr<const LeafSpecies> positions, size_t n,
                                       Scope scope, const char *label, const Config &cfg) {
    CompactBuilder builder;
    builder.scope = scope;
    builder.label = label;
    builder.out.positions = std::move(positions); // read by the check's missing species
    const size_t batch = std::max<size_t>(1, std::min<size_t>(256, size_t(std::max(1, cfg.threads)) * 8));
    for (size_t from = 0; from < genes.size(); from += batch)
        builder.add(genes, from, std::min(batch, genes.size() - from), n, cfg);
    return builder.finish(cfg);
}
inline CompactComponents compact_disco(const std::vector<Tree> &genes, size_t n, Scope scope,
                                       const char *label, const Config &cfg) {
    return compact_disco(HeldGeneTrees(genes), LeafSpecies::of(genes), n, scope, label, cfg);
}

// Binary event-tagged gene trees after preprocessing, kept for restriction
// only: the species in leaf order (shared with the DISCO components), one
// shape bit per node in postorder (1 = internal) and one event bit per
// internal node in postorder (1 = duplication), about 4.3 bytes per leaf
// instead of a Tree. restricted() returns restrict_tree's result exactly.
struct CompactGenes {
    std::shared_ptr<const LeafSpecies> leaves;
    std::vector<uint64_t> node_off{0}, inner_off{0}; // per tree + 1
    std::vector<uint64_t> shape, events;
    size_t size() const {
        return node_off.size() - 1;
    }
    uint64_t bytes() const {
        return (node_off.capacity() + inner_off.capacity() + shape.capacity() +
                events.capacity()) * 8;
    }
    // False, leaving `out` empty, unless every tree is binary and its leaves
    // in postorder are `species`' leaf order.
    static bool build(const std::vector<Tree> &genes, std::shared_ptr<const LeafSpecies> species,
                      CompactGenes &out) {
        out = CompactGenes{};
        if (!species || species->offsets.size() != genes.size() + 1)
            return false;
        auto set = [](std::vector<uint64_t> &bits, uint64_t at) {
            if (bits.size() <= at >> 6)
                bits.resize((at >> 6) + 1, 0);
            bits[at >> 6] |= uint64_t(1) << (at & 63);
        };
        out.node_off.reserve(genes.size() + 1);
        out.inner_off.reserve(genes.size() + 1);
        uint64_t node = 0, inner = 0;
        for (size_t t = 0; t < genes.size(); ++t) {
            const Tree &gene = genes[t];
            if (gene.scoped || !gene.missing.empty())
                return out = CompactGenes{}, false;
            uint64_t k = species->offsets[t];
            if (gene.root != none)
                for (Id i : gene.postorder()) {
                    const Node &v = gene.nodes[i];
                    if (v.child == none) {
                        if (k >= species->offsets[t + 1] || species->species[k] != v.taxon)
                            return out = CompactGenes{}, false;
                        ++k, ++node;
                        continue;
                    }
                    const Id right = gene.nodes[v.child].next;
                    if (right == none || gene.nodes[right].next != none)
                        return out = CompactGenes{}, false;
                    set(out.shape, node++);
                    if (v.event == DUPLICATION)
                        set(out.events, inner);
                    ++inner;
                }
            if (k != species->offsets[t + 1])
                return out = CompactGenes{}, false;
            out.node_off.push_back(node);
            out.inner_off.push_back(inner);
        }
        out.shape.resize((node + 63) / 64, 0);
        out.events.resize((inner + 63) / 64, 0);
        out.shape.shrink_to_fit();
        out.events.shrink_to_fit();
        out.leaves = std::move(species);
        return true;
    }
    // Appends the shape and event bits of one more tree; false unless it is
    // binary. Its species in leaf order go to the shared LeafSpecies.
    bool append(const Tree &gene) {
        if (gene.scoped || !gene.missing.empty())
            return false;
        auto set = [](std::vector<uint64_t> &bits, uint64_t at) {
            if (bits.size() <= at >> 6)
                bits.resize((at >> 6) + 1, 0);
            bits[at >> 6] |= uint64_t(1) << (at & 63);
        };
        uint64_t node = node_off.back(), inner = inner_off.back();
        if (gene.root != none)
            for (Id i : gene.postorder()) {
                const Node &v = gene.nodes[i];
                if (v.child == none) {
                    ++node;
                    continue;
                }
                const Id right = gene.nodes[v.child].next;
                if (right == none || gene.nodes[right].next != none)
                    return false;
                set(shape, node++);
                if (v.event == DUPLICATION)
                    set(events, inner);
                ++inner;
            }
        node_off.push_back(node);
        inner_off.push_back(inner);
        return true;
    }
    // The parsed tree t: the same nodes, in the same order, as parse_newick.
    void tree(size_t t, Tree &out) const {
        rebuild(t, [](Id taxon) { return int64_t(taxon); }, out);
    }
    // restrict_tree(genes[t], map) without the gene tree.
    void restricted(size_t t, const std::vector<int> &map, Tree &out) const {
        rebuild(t, [&](Id taxon) { return taxon < map.size() ? int64_t(map[taxon]) : int64_t(-1); },
                out);
    }
    template <class Map> void rebuild(size_t t, Map map, Tree &out) const {
        out = Tree{};
        thread_local std::vector<Id> stack;
        stack.clear();
        uint64_t k = leaves->offsets[t], inner = inner_off[t];
        for (uint64_t b = node_off[t]; b < node_off[t + 1]; ++b) {
            if (!((shape[b >> 6] >> (b & 63)) & 1)) {
                const int64_t mapped = map(leaves->species[k++]);
                if (mapped >= 0) {
                    Node node;
                    node.taxon = Id(mapped);
                    node.lo = uint32_t(out.leaves.size());
                    node.hi = node.lo + 1;
                    out.leaves.push_back(node.taxon);
                    stack.push_back(Id(out.nodes.size()));
                    out.nodes.push_back(node);
                } else
                    stack.push_back(none);
                continue;
            }
            const bool duplication = (events[inner >> 6] >> (inner & 63)) & 1;
            ++inner;
            const Id right = stack.back();
            stack.pop_back();
            const Id left = stack.back();
            if (left != none && right != none) {
                const Id id = Id(out.nodes.size());
                Node node;
                node.child = left;
                node.event = duplication ? DUPLICATION : SPECIATION;
                node.lo = out.nodes[left].lo;
                node.hi = uint32_t(out.leaves.size());
                out.nodes.push_back(node);
                out.nodes[left].parent = id;
                out.nodes[left].next = right;
                out.nodes[right].parent = id;
                out.nodes[right].next = none;
                stack.back() = id;
            } else if (left == none)
                stack.back() = right;
        }
        out.root = stack.empty() ? none : stack.back();
        if (out.root == none) {
            out.nodes.clear();
            out.leaves.clear();
        }
    }
};

// restrict_genes for compact gene trees: the same trees in the same order.
inline std::vector<Tree> restrict_genes(const CompactGenes &genes, const std::vector<Id> &sel,
                                        size_t n, int threads) {
    std::vector<int> map(n, -1);
    for (size_t i = 0; i < sel.size(); ++i)
        map.at(sel[i]) = int(i);
    std::vector<Tree> o;
    o.reserve(genes.size());
    const size_t window = size_t(std::max(1, std::min(threads, 64)));
    for (size_t begin = 0; begin < genes.size(); begin += window) {
        const size_t count = std::min(window, genes.size() - begin);
        std::vector<Tree> prepared(count);
        parallel_for(count, threads, [&](size_t i) { genes.restricted(begin + i, map, prepared[i]); });
        for (auto &tree : prepared)
            if (tree.root != none)
                o.push_back(std::move(tree));
    }
    return o;
}
// Compact gene trees as GeneTrees, each rebuilt when asked for.
class CompactGeneTrees final : public GeneTrees {
    const CompactGenes &genes_;

  public:
    explicit CompactGeneTrees(const CompactGenes &genes) : genes_(genes) {}
    size_t size() const override {
        return genes_.size();
    }
    size_t node_count(size_t t) const override {
        return size_t(genes_.node_off[t + 1] - genes_.node_off[t]);
    }
    const Tree &get(size_t t, Tree &scratch) const override {
        genes_.tree(t, scratch);
        return scratch;
    }
};

// The trees of a file straight into compact form, with the species
// registered in read_trees' order. False at the first tree that is not
// binary, leaving `out` empty; the caller then reads the file again with
// read_trees into a fresh registry.
//
// Windows of trees are parsed in parallel, each tree into a registry of its
// own (local identifiers in order of first appearance in the tree), and its
// names are looked up in the shared registry as it stood before the window.
// The names not there yet are then added in tree order and, within a tree,
// in local order: exactly the order in which parsing the trees one after
// another would add them, so every species identifier is the same.
inline bool read_compact_genes(const std::string &path, Registry &registry, CompactGenes &out,
                               int threads = 1) {
    out = CompactGenes{};
    auto species = std::make_shared<LeafSpecies>();
    std::ifstream f(path, std::ios::binary);
    if (!f)
        throw std::runtime_error("Cannot open tree file: " + path);
    TreeTexts texts(f);
    // At most `threads` trees (64) and about 1 GiB of text are held at once.
    const size_t window = size_t(std::max(1, std::min(threads, 64)));
    constexpr size_t window_bytes = size_t(1) << 30;
    size_t count = 0;
    bool more = true;
    while (more) {
        std::vector<std::string> batch;
        size_t bytes = 0;
        while (batch.size() < window && bytes < window_bytes) {
            std::string text;
            if (!texts.next(text)) {
                more = false;
                if (text.find_first_not_of(" \r\n\t") != std::string::npos)
                    batch.push_back(std::move(text));
                break;
            }
            bytes += text.size();
            batch.push_back(std::move(text));
        }
        count += batch.size();
        std::vector<Tree> trees(batch.size());
        std::vector<std::vector<std::string>> names(batch.size());
        std::vector<std::vector<Id>> global(batch.size());
        // A tree that fails to parse fails when its turn comes, after the
        // trees before it, as when they are parsed one after another.
        std::vector<std::exception_ptr> failed(batch.size());
        parallel_for(batch.size(), threads, [&](size_t i) {
            try {
                Registry local;
                trees[i] = parse_newick(batch[i], local, true, true);
                names[i] = std::move(local.names);
            } catch (...) {
                failed[i] = std::current_exception();
            }
            std::string().swap(batch[i]);
            global[i].resize(names[i].size());
            for (size_t k = 0; k < names[i].size(); ++k)
                global[i][k] = registry.find(names[i][k]);
        });
        for (size_t i = 0; i < trees.size(); ++i) {
            if (failed[i])
                std::rethrow_exception(failed[i]);
            for (size_t k = 0; k < names[i].size(); ++k)
                if (global[i][k] == none)
                    global[i][k] = registry.add(names[i][k]);
            std::vector<std::string>().swap(names[i]);
            Tree &gene = trees[i];
            for (Node &node : gene.nodes)
                if (node.child == none && node.taxon != none)
                    node.taxon = global[i][node.taxon];
            for (Id &leaf : gene.leaves)
                leaf = global[i][leaf];
            if (!out.append(gene)) {
                out = CompactGenes{};
                return false;
            }
            species->species.insert(species->species.end(), gene.leaves.begin(), gene.leaves.end());
            species->offsets.push_back(species->species.size());
            gene = Tree{};
        }
    }
    if (!count)
        throw std::invalid_argument("Empty gene tree file");
    out.shape.resize((out.node_off.back() + 63) / 64, 0);
    out.events.resize((out.inner_off.back() + 63) / 64, 0);
    out.shape.shrink_to_fit();
    out.events.shrink_to_fit();
    out.node_off.shrink_to_fit();
    out.inner_off.shrink_to_fit();
    species->species.shrink_to_fit();
    species->offsets.shrink_to_fit();
    out.leaves = std::move(species);
    return true;
}

} // namespace stelar
