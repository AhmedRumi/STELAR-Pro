#include "scopes.hpp"
#include <fstream>
#include <numeric>
#include <sstream>
#if defined(__GLIBC__)
#include <malloc.h>
#endif

namespace stelar::scope_experiment {
namespace {
void unite(Bits &a, const Bits &b) {
    if (a.size() < b.size()) a.resize(b.size());
    for (size_t i = 0; i < b.size(); ++i) a[i] |= b[i];
}
void insert(Bits &a, Id x) {
    if (a.size() <= x/64) a.resize(x/64+1);
    a[x/64] |= uint64_t(1) << (x%64);
}
Bits merge(Bits a, Bits b) {
    if (a.size() < b.size()) a.swap(b);
    unite(a, b);
    return a;
}
struct GuideIndex {
    const Tree &tree;
    std::vector<Id> leaf, depth;
    std::vector<std::vector<Id>> up;
    GuideIndex(const Tree &t, size_t n) : tree(t), leaf(n, none), depth(t.nodes.size()) {
        if (t.root == none || !t.binary() || t.leaves.size() != n)
            throw std::invalid_argument("scope guide must contain every species exactly once");
        size_t levels = 1;
        while ((size_t(1) << levels) < t.nodes.size()) ++levels;
        up.assign(levels, std::vector<Id>(t.nodes.size()));
        std::vector<Id> pending{t.root};
        while (!pending.empty()) {
            const Id u = pending.back(); pending.pop_back();
            const Id p = t.nodes[u].parent;
            up[0][u] = p == none ? u : p;
            depth[u] = p == none ? 0 : depth[p] + 1;
            for (size_t j = 1; j < levels; ++j) up[j][u] = up[j-1][up[j-1][u]];
            if (t.nodes[u].child == none) {
                const Id x = t.nodes[u].taxon;
                if (x >= n || leaf[x] != none)
                    throw std::invalid_argument("duplicate/unknown species in scope guide");
                leaf[x] = u;
            } else {
                const auto children = t.children(u);
                for (auto it = children.rbegin(); it != children.rend(); ++it) pending.push_back(*it);
            }
        }
        if (std::find(leaf.begin(), leaf.end(), none) != leaf.end())
            throw std::invalid_argument("missing species in scope guide");
    }
    Id lca(Id a, Id b) const {
        if (depth[a] < depth[b]) std::swap(a,b);
        uint32_t delta = depth[a] - depth[b];
        for (size_t j = 0; delta; ++j, delta >>= 1) if (delta & 1) a = up[j][a];
        if (a == b) return a;
        for (size_t j = up.size(); j-- > 0;) if (up[j][a] != up[j][b]) {
            a = up[j][a]; b = up[j][b];
        }
        return up[0][a];
    }
    Bits clade(Id u) const {
        Bits result;
        for (uint32_t i = tree.nodes[u].lo; i < tree.nodes[u].hi; ++i)
            insert(result, tree.leaves[i]);
        return result;
    }
};
struct Component {
    Bits observed, baseline, kept_arm, forbidden;
    std::vector<Id> children;
    Id guide_lca = none;
    size_t source = std::numeric_limits<size_t>::max();
    bool cut_left = false;
};
struct State {
    Bits full, residual;
    std::vector<Id> below;
    Id guide_lca = none;
};
struct Plan {
    std::vector<Component> components; // DISCO postorder, including filtered cuts and top
    Id top = none;
    size_t mapped = 0;
};
Plan make_plan(const Tree &gene, size_t n, const GuideIndex *guide) {
    if (!gene.binary()) throw std::invalid_argument("experimental scopes require binary tagged genes");
    Plan plan;
    std::vector<State> frontier(gene.nodes.size());
    std::vector<Id> cuts(gene.nodes.size(), none);
    for (Id u : gene.postorder()) {
        const auto &node = gene.nodes[u];
        if (node.child == none) {
            frontier[u].full = singleton(node.taxon);
            frontier[u].residual = frontier[u].full;
            if (guide) frontier[u].guide_lca = guide->leaf.at(node.taxon);
            continue;
        }
        const auto ch = gene.children(u);
        State left = std::move(frontier[ch[0]]), right = std::move(frontier[ch[1]]);
        const Id mapped = guide ? guide->lca(left.guide_lca, right.guide_lca) : none;
        plan.mapped += guide != nullptr;
        State out;
        Id cut_id = none;
        if (node.event == DUPLICATION) {
            Component cut;
            cut.cut_left = cardinality(left.full) < cardinality(right.full); // tie cuts right
            auto &detached = cut.cut_left ? left : right;
            auto &kept = cut.cut_left ? right : left;
            cut.observed = std::move(detached.residual);
            cut.kept_arm = kept.residual;
            out.residual = std::move(kept.residual);
            cut.guide_lca = mapped;
            cut_id = Id(plan.components.size());
            cuts[u] = cut_id;
            plan.components.push_back(std::move(cut));
        } else {
            // Pre-cut sibling masks preserve exclusions even if the sibling
            // disappears from the eventual single-copy residual.
            for (Id c : left.below) unite(plan.components[c].forbidden, right.full);
            for (Id c : right.below) unite(plan.components[c].forbidden, left.full);
            out.residual = merge(std::move(left.residual), std::move(right.residual));
        }
        out.full = merge(std::move(left.full), std::move(right.full));
        if (left.below.size() < right.below.size()) left.below.swap(right.below);
        left.below.insert(left.below.end(), right.below.begin(), right.below.end());
        out.below = std::move(left.below);
        if (cut_id != none) {
            plan.components[cut_id].baseline = out.full;
            out.below.push_back(cut_id);
        }
        out.guide_lca = mapped;
        frontier[u] = std::move(out);
    }
    Component top;
    top.observed = std::move(frontier[gene.root].residual);
    top.baseline = full_set(n);
    top.guide_lca = guide ? frontier[gene.root].guide_lca : none;
    plan.top = Id(plan.components.size());
    plan.components.push_back(std::move(top));
    // Rebuild just the component dependencies, without any completed topology.
    std::vector<std::pair<Id, Id>> pending{{gene.root, plan.top}};
    while (!pending.empty()) {
        const auto [u, parent] = pending.back(); pending.pop_back();
        if (gene.nodes[u].child == none) continue;
        const auto ch = gene.children(u);
        const Id c = cuts[u];
        if (c == none) {
            pending.emplace_back(ch[1], parent);
            pending.emplace_back(ch[0], parent);
        } else {
            auto &cut = plan.components[c];
            plan.components[parent].children.push_back(c);
            pending.emplace_back(cut.cut_left ? ch[0] : ch[1], c);
            pending.emplace_back(cut.cut_left ? ch[1] : ch[0], parent);
        }
    }
    return plan;
}
struct Counts {
    size_t mapped = 0, baseline = 0, extra = 0, blocked = 0, top = 0, inserted = 0;
    void add(const Counts &b) {
        mapped += b.mapped; baseline += b.baseline; extra += b.extra;
        blocked += b.blocked; top += b.top; inserted += b.inserted;
    }
};
struct ScopeStorage {
    std::vector<Tree> *trees = nullptr; // tiny independent reference tests
    const CompactComponents *compact = nullptr;
    std::vector<Bits> *masks = nullptr;
    size_t size() const { return trees ? trees->size() : compact->size(); }
    bool matches(size_t c, const Bits &observed) const {
        if (trees)
            return trees->at(c).leaves.size()==cardinality(observed) &&
                   subset(trees->at(c).taxa(),observed);
        if (compact->leaves(c)!=cardinality(observed)) return false;
        for (uint64_t k=compact->leaf_off[c];k<compact->leaf_off[c+1];++k)
            if (!contains(observed,compact->taxa[k])) return false;
        return true;
    }
    void put(size_t c, Bits missing) {
        if (trees) {
            trees->at(c).scoped=true;
            trees->at(c).missing=std::move(missing);
        } else masks->at(c)=std::move(missing);
    }
};
void set_missing(const Component &c, Bits missing, ScopeStorage &disco) {
    if (c.source == std::numeric_limits<size_t>::max()) return;
    disco.put(c.source,std::move(missing));
}
Counts guide_scopes(Plan &plan, const GuideIndex &guide, ScopeStorage &disco) {
    Counts counts; counts.mapped = plan.mapped;
    for (Id i = 0; i < plan.components.size(); ++i) {
        const auto &c = plan.components[i];
        if (c.source == std::numeric_limits<size_t>::max()) continue;
        auto missing = set_difference(c.baseline, c.observed);
        if (i == plan.top) counts.top += cardinality(missing);
        else {
            counts.baseline += cardinality(missing);
            auto extra = set_difference(guide.clade(c.guide_lca), c.baseline);
            const size_t before = cardinality(extra);
            extra = set_difference(extra, c.forbidden);
            counts.blocked += before - cardinality(extra);
            counts.extra += cardinality(extra);
            unite(missing, extra);
        }
        counts.inserted += cardinality(missing);
        set_missing(c, std::move(missing), disco);
    }
    return counts;
}
// nearest(x, present, held) is the nearest present species of x in the order
// of the completion (none when nothing is present); present[a] != 0 marks the
// present species and held lists them.
template <class Nearest>
Counts top_down_scopes(Plan &plan, ScopeStorage &disco, size_t n, const Nearest &nearest) {
    Counts counts;
    struct Pending { Id component; Bits inherited; };
    std::vector<Pending> pending{{plan.top, {}}};
    // One per family worker, reused across components and reset through held:
    // the original anchor of every present species, and its presence flag.
    std::vector<Id> anchor_origin(n, none), held;
    std::vector<uint8_t> present(n, 0);
    while (!pending.empty()) {
        auto item = std::move(pending.back()); pending.pop_back();
        const auto &c = plan.components[item.component];
        Bits target = c.baseline;
        unite(target, item.inherited);
        unite(target, c.observed);
        auto inserted = set_difference(target, c.observed);
        if (item.component == plan.top) counts.top += cardinality(inserted);
        if (c.source != std::numeric_limits<size_t>::max()) {
            counts.inserted += cardinality(inserted);
            if (item.component != plan.top)
                counts.baseline += cardinality(set_difference(c.baseline, c.observed));
            set_missing(c, inserted, disco);
        }
        for (Id x : held) { anchor_origin[x] = none; present[x] = 0; }
        held.clear();
        for (Id x : members(c.observed)) { anchor_origin[x] = x; present[x] = 1; held.push_back(x); }
        // Exactly mirrors ascending-ID nearest-anchor completion. An inserted
        // leaf follows its anchor's original lineage, including anchor chains.
        const auto inserted_species = members(inserted);
        for (Id x : inserted_species) {
            const Id a = nearest(x, present.data(), held);
            if (a == none || anchor_origin[a] == none)
                throw std::runtime_error("empty scope component");
            anchor_origin[x] = anchor_origin[a];
            present[x] = 1;
            held.push_back(x);
        }
        for (Id child : c.children) {
            const auto &d = plan.components[child];
            Bits pass;
            for (Id x : inserted_species) {
                if (contains(d.baseline, x) || !contains(d.kept_arm, anchor_origin[x])) continue;
                if (contains(d.forbidden, x)) ++counts.blocked;
                else { insert(pass,x); ++counts.extra; }
            }
            pending.push_back({child, std::move(pass)});
        }
    }
    return counts;
}

template <class Nearest>
void adjust_with(const std::vector<Tree> &genes, ScopeStorage disco, const Tree &guide,
                 size_t n, const Config &cfg, Kind kind, size_t minimum, const Nearest &nearest) {
    if (!minimum) throw std::invalid_argument("invalid minimum component size");
    std::unique_ptr<GuideIndex> index;
    if (kind == Kind::GUIDE_BOUNDED) index = std::make_unique<GuideIndex>(guide,n);
    Counts total;
    size_t next = 0;
    const size_t wave = std::max<size_t>(1, std::min<size_t>(32, std::max(1,cfg.threads)));
    for (size_t from = 0; from < genes.size(); from += wave) {
        const size_t count = std::min(wave, genes.size()-from);
        std::vector<Plan> plans(count);
        parallel_for(count, cfg.threads, [&](size_t i) {
            plans[i] = make_plan(genes[from+i], n, index.get());
        });
        for (auto &plan : plans) for (auto &c : plan.components) {
            if (cardinality(c.observed) < minimum) continue;
            if (next >= disco.size() || !disco.matches(next,c.observed))
                throw std::runtime_error("experimental scope/DISCO component order mismatch");
            c.source = next++;
        }
        std::vector<Counts> results(count);
        parallel_for(count,cfg.threads,[&](size_t i) {
            results[i] = kind == Kind::GUIDE_BOUNDED
                ? guide_scopes(plans[i],*index,disco)
                : top_down_scopes(plans[i],disco,n,nearest);
        });
        for (const auto &result : results) total.add(result);
    }
    if (next != disco.size()) throw std::runtime_error("unmatched experimental DISCO components");
    std::ostringstream message;
    message << "Experimental " << (kind == Kind::GUIDE_BOUNDED ? "guide-bounded" : "top-down")
            << " scopes: " << total.mapped << " bottom-up guide LCA merges; "
            << total.baseline << " observed duplication insertions; " << total.extra
            << " inferred additions/passes; " << total.blocked << " speciation exclusions; "
            << total.top << " top insertions; " << total.inserted
            << " retained-component insertions; at most " << wave << " live family plans";
    log(cfg,message.str());
}
} // namespace

void adjust_scopes(const std::vector<Tree> &genes, std::vector<Tree> &disco, const Tree &guide,
                   const std::vector<Id> &rows, size_t n, const Config &cfg, Kind kind,
                   size_t minimum) {
    if (kind == Kind::TOP_DOWN && rows.size() != n*n)
        throw std::invalid_argument("top-down scopes require ranked anchors");
    adjust_with(genes,ScopeStorage{&disco},guide,n,cfg,kind,minimum,
                [&rows,n](Id x, const uint8_t *present, const std::vector<Id> &) {
                    for (size_t rank = 0; rank < n; ++rank) {
                        const Id a = rows[size_t(x)*n + rank];
                        if (present[a]) return a;
                    }
                    return none;
                });
}

void adjust_scopes(const std::vector<Tree> &genes, std::vector<Tree> &disco, const Tree &guide,
                   const NearestLists &lists, const SimilarityMatrix &matrix, size_t n,
                   const Config &cfg, Kind kind, size_t minimum) {
    if (kind == Kind::TOP_DOWN && (matrix.n != n || lists.n != n))
        throw std::invalid_argument("top-down scopes require the similarity matrix");
    adjust_with(genes,ScopeStorage{&disco},guide,n,cfg,kind,minimum,
                [&](Id x, const uint8_t *present, const std::vector<Id> &held) {
                    return nearest_present(lists,matrix,x,present,held);
                });
}

namespace {
void add_candidates_impl(CandidateSpace &candidates, const std::vector<Tree> &genes,
                    std::vector<Tree> *owned, const Registry &registry, const Config &cfg, Kind kind) {
    if (cfg.exhaustive) {
        // Same independent exhaustive/cross flags as production. Exhaustive
        // explicitly selects the shared global-completion construction.
        if (owned) add_s4_candidates(candidates,std::move(*owned),registry,cfg);
        else add_s4_candidates(candidates,genes,registry,cfg);
        return;
    }
    const size_t n = registry.size();
    auto clock=std::chrono::steady_clock::now();
    auto lap=[&] {
        auto now=std::chrono::steady_clock::now();
        double seconds=std::chrono::duration<double>(now-clock).count();
        clock=now; return seconds;
    };
    // Same cuts and component order as decompose; only the compact topology
    // survives. Experimental scope masks replace the duplication intervals.
    auto disco = compact_disco(genes,n,Scope::DUPLICATION,"S2 scoped",cfg);
    const double disco_seconds=lap();
    if (!disco.size()) {
        if (!cfg.dump_completed.empty()) {
            std::ofstream empty(cfg.dump_completed);
            if (!empty) throw std::runtime_error("cannot open completed-tree dump");
        }
        log(cfg,"No DISCO component has four leaves; completion/UPGMA skipped");
        return;
    }
    // Production S2's similarity: one packed half matrix and the nearest-species
    // lists of its completion, no n x n rank table. The anchors are those of
    // sorted_rows (top-down routing reads them even for filtered ancestors).
    auto matrix = compact_similarity(disco,n,cfg);
    const double matrix_seconds=lap();
    log(cfg,sim_stats.summary());
    const size_t width = completion_list_width();
    CompletionStats completion;
    std::vector<std::vector<Id>> anchors;
    std::vector<Bits> masks(disco.size());
    ScopeStorage storage{nullptr,&disco,&masks};
    auto adjust=[&](const Tree &guide,const NearestLists &lists) {
        adjust_with(genes,storage,guide,n,cfg,kind,4,
            [&](Id x,const uint8_t *present,const std::vector<Id> &held) {
                return nearest_present(lists,matrix,x,present,held);
            });
    };
    Tree guide;
    double scope_seconds=0,anchor_seconds=0,upgma_seconds=0;
    if (kind == Kind::TOP_DOWN) {
        NearestLists lists = nearest_lists(matrix,cfg,width);
        anchor_seconds+=lap();
        adjust(guide,lists);
        scope_seconds=lap();
        anchors = compact_anchors(disco,masks,matrix,&lists,cfg,&completion);
        anchor_seconds+=lap();
        lists = NearestLists();
        guide = upgma(std::move(matrix),cfg);
        upgma_seconds=lap();
    } else {
        // The guide bounds the scopes, which the completion then reads from
        // the matrix that UPGMA consumes: UPGMA takes a copy (no more than
        // the matrix and rank table of before).
        guide = upgma(SimilarityMatrix(matrix),cfg);
        upgma_seconds=lap();
        adjust(guide,NearestLists());
        scope_seconds=lap();
        anchors = compact_anchors(disco,masks,matrix,nullptr,cfg,&completion);
        matrix = SimilarityMatrix();
        anchor_seconds=lap();
    }
    // Scope planning is the last consumer of the original node graphs. The
    // final weight observations already own their compact membership indexes.
    if (owned) {
        std::vector<Tree>().swap(*owned);
#if defined(__GLIBC__)
        malloc_trim(0);
#endif
    }
    disco.positions.reset(); // masks now own every required scope
    if (completion.trees) {
        std::ostringstream line;
        line << "Completion anchors: the " << completion.list_width << " nearest species of " << n
             << " species (no n x n rank table); " << completion.insertions << " insertions into "
             << completion.trees << " components: " << completion.list_hits
             << " anchors from the lists, " << completion.searches
             << " by a search over the component's species (" << completion.search_reads
             << " similarities read)";
        log(cfg,line.str());
    }
    std::ofstream dump;
    if (!cfg.dump_completed.empty()) {
        dump.open(cfg.dump_completed);
        if (!dump) throw std::runtime_error("cannot open completed-tree dump");
    }
    const size_t batch = std::max<size_t>(64,std::min<size_t>(256,size_t(std::max(1,cfg.threads))*8));
    size_t inserted = 0, excluded = 0, complete = 0;
    const size_t before = candidates.sets.records.size();
    double complete_seconds=0,insert_seconds=0;
    std::vector<Tree> trees;
    for (size_t from = 0; from < disco.size(); from += batch) {
        const size_t count = std::min(batch,disco.size()-from);
        trees.assign(count,Tree{});
        parallel_for(count,cfg.threads,[&](size_t i) {
            disco.tree(from+i,trees[i]);
            trees[i].missing=std::move(masks[from+i]);
        });
        for (size_t i = 0; i < count; ++i) {
            const auto &t = trees[i];
            const size_t missing = cardinality(t.missing);
            inserted += missing; complete += missing == 0;
            excluded += n-t.leaves.size()-missing;
        }
        lap();
        parallel_for(count,cfg.threads,[&](size_t i) {
            complete_tree_anchored(trees[i],anchors[from+i],n,true);
            std::vector<Id>().swap(anchors[from+i]);
        });
        complete_seconds+=lap();
        // Current S2's duplicate-aware preparation/lookups on workers and
        // deterministic interning, retaining only compact novel exemplars.
        candidates.add_trees(trees,false,cfg.threads);
        for (size_t i = 0; i < count; ++i) {
            auto &t = trees[i];
            if (dump) dump << newick(t,registry) << '\n';
            t = Tree{}; // topology dies immediately after deterministic extraction
        }
        insert_seconds+=lap();
    }
    const size_t after = candidates.sets.records.size();
    candidates.add_tree(guide,false);
    std::ostringstream message;
    message << "DISCO scopes: " << complete << " components already complete; " << inserted
            << " leaves inserted; " << excluded << " outside-scope insertions avoided. Candidates: +"
            << after-before << " DISCO, +" << candidates.sets.records.size()-after
            << " UPGMA; " << candidates.splits.size() << " unique local splits";
    log(cfg,message.str());
    std::ostringstream stages;
    stages << "Candidate stages: DISCO " << disco_seconds << " s, triplet similarity "
           << matrix_seconds << " s, completion anchors " << anchor_seconds << " s, UPGMA "
           << upgma_seconds << " s, completion " << complete_seconds
           << " s, candidate insertion " << insert_seconds << " s";
    log(cfg,stages.str());
    log(cfg,"Experimental scope planning: "+std::to_string(scope_seconds)+" s");
}
}
void add_candidates(CandidateSpace &candidates,const std::vector<Tree> &genes,
                    const Registry &registry,const Config &cfg,Kind kind) {
    add_candidates_impl(candidates,genes,nullptr,registry,cfg,kind);
}
void add_candidates(CandidateSpace &candidates,std::vector<Tree> &&genes,
                    const Registry &registry,const Config &cfg,Kind kind) {
    add_candidates_impl(candidates,genes,&genes,registry,cfg,kind);
}
} // namespace stelar::scope_experiment
