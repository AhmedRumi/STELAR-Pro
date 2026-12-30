// Production S3 distributes disjoint edge groups in one component sweep. The
// DP variant needs original event-tagged gene restrictions as well. Retain
// those restrictions as compact streams, not a forest of node graphs, and
// consume/release one local GPU DP at a time in the original edge order.
struct PartitionInput {
    CompactGenes genes;
    std::shared_ptr<LeafSpecies> leaves = std::make_shared<LeafSpecies>();
    CompactComponents components;
    std::vector<Id> source;
    PartitionInput() { genes.leaves=leaves; }
};
struct PartitionInputs {
    std::vector<PartitionInput> groups;
    std::vector<int> group_of;
    std::vector<Id> local_of;
};

namespace partition_distribution {
struct Item { Id group, local; uint32_t meeting; };
struct Run { Id group; Tree tree; };
struct Scratch {
    std::vector<uint32_t> last, minima, operators;
    std::vector<Id> values;
    std::vector<Item> items;
};

// The LCA between successive retained leaves gives their induced topology.
// Keep its event bit too: duplications must NOT become scoring observations.
template <class Species>
std::vector<Run> distribute(const Species &species,const uint32_t *gaps,size_t count,
                            const PartitionInputs &inputs,Scratch &s) {
    s.last.resize(inputs.groups.size(),UINT32_MAX);
    s.minima.clear(); s.items.clear();
    for (uint32_t p=0;p<count;++p) {
        if (p) {
            while (!s.minima.empty() && (gaps[s.minima.back()]>>1)>=(gaps[p-1]>>1))
                s.minima.pop_back();
            s.minima.push_back(p-1);
        }
        const Id x=species[p];
        const int group=inputs.group_of.at(x);
        if (group<0) continue;
        uint32_t meet=0;
        if (s.last[group]!=UINT32_MAX) {
            auto at=std::lower_bound(s.minima.begin(),s.minima.end(),s.last[group]);
            if (at==s.minima.end()) throw std::logic_error("missing group LCA");
            meet=gaps[*at];
        }
        s.last[group]=p;
        s.items.push_back({Id(group),inputs.local_of[x],meet});
    }
    for (const Item &i:s.items) s.last[i.group]=UINT32_MAX;
    std::stable_sort(s.items.begin(),s.items.end(),
        [](const Item &a,const Item &b) { return a.group<b.group; });
    std::vector<Run> result;
    for (size_t first=0;first<s.items.size();) {
        size_t end=first+1;
        while (end<s.items.size() && s.items[end].group==s.items[first].group) ++end;
        Tree tree;
        tree.nodes.reserve(2*(end-first)-1); tree.leaves.reserve(end-first);
        s.operators.clear(); s.values.clear();
        auto reduce=[&] {
            const uint32_t gap=s.operators.back(); s.operators.pop_back();
            const Id right=s.values.back(); s.values.pop_back();
            const Id left=s.values.back(); s.values.pop_back();
            const Id id=Id(tree.nodes.size());
            Node node; node.child=left; node.event=(gap&1)?SPECIATION:DUPLICATION;
            node.lo=tree.nodes[left].lo; node.hi=tree.nodes[right].hi;
            tree.nodes.push_back(node);
            tree.nodes[left].parent=tree.nodes[right].parent=id;
            tree.nodes[left].next=right; tree.nodes[right].next=none;
            s.values.push_back(id);
        };
        for (size_t i=first;i<end;++i) {
            if (i>first) {
                const uint32_t gap=s.items[i].meeting;
                while (!s.operators.empty() && (s.operators.back()>>1)>(gap>>1)) reduce();
                s.operators.push_back(gap);
            }
            Node leaf; leaf.taxon=s.items[i].local;
            leaf.lo=uint32_t(tree.leaves.size()); leaf.hi=leaf.lo+1;
            tree.leaves.push_back(leaf.taxon);
            s.values.push_back(Id(tree.nodes.size())); tree.nodes.push_back(leaf);
        }
        while (!s.operators.empty()) reduce();
        if (s.values.size()!=1) throw std::logic_error("invalid induced group tree");
        tree.root=s.values.back();
        result.push_back({s.items[first].group,std::move(tree)});
        first=end;
    }
    return result;
}
void append_component(PartitionInput &input,const Tree &tree,Id source) {
    auto &c=input.components;
    uint64_t bit=2*c.leaf_off.back()-c.size();
    c.shape.resize((bit+tree.nodes.size()+63)/64,0);
    for (const Node &node:tree.nodes) {
        if (node.child!=none) c.shape[bit>>6]|=uint64_t(1)<<(bit&63);
        ++bit;
    }
    c.taxa.insert(c.taxa.end(),tree.leaves.begin(),tree.leaves.end());
    c.leaf_off.push_back(c.taxa.size());
    c.scope_tree.push_back(0); c.scope_lo.push_back(0); c.scope_hi.push_back(0);
    input.source.push_back(source);
}

// Bounded source windows, largest first on workers, stable append in family /
// component order. No workers modify the shared per-group compact streams.
template <class Size,class Build,class Append>
void sweep(size_t count,const Config &cfg,Size size,Build build,Append append) {
    const size_t widest=std::min<size_t>(256,4*size_t(std::max(1,cfg.threads)));
    const size_t budget=std::clamp(available_memory_bytes()/16,size_t(16)<<20,size_t(1)<<30);
    for (size_t first=0;first<count;) {
        size_t end=first,bytes=0;
        while (end<count && end-first<widest) {
            size_t cost=size(end)*80;
            if (end>first && cost>budget-std::min(bytes,budget)) break;
            bytes+=cost; ++end;
        }
        std::vector<std::vector<Run>> ready(end-first);
        std::vector<size_t> order(end-first); std::iota(order.begin(),order.end(),0);
        std::stable_sort(order.begin(),order.end(),[&](size_t a,size_t b) {
            return size(first+a)>size(first+b);
        });
        parallel_for(order.size(),cfg.threads,[&](size_t at) {
            thread_local Scratch scratch;
            const size_t i=order[at]; ready[i]=build(first+i,scratch);
        });
        for (size_t i=0;i<ready.size();++i)
            for (auto &run:ready[i]) append(first+i,run);
        first=end;
    }
}
} // namespace partition_distribution

template <class Genes>
std::unique_ptr<PartitionInputs> distribute_partition_inputs(const Genes &genes,
    const CompactComponents &components,const std::vector<std::vector<Id>> &groups,
    size_t n,const Config &cfg,const DenseForest *existing=nullptr) {
    auto result=std::make_unique<PartitionInputs>();
    result->groups.resize(groups.size()); result->group_of.assign(n,-1);
    result->local_of.assign(n,none);
    for (Id g=0;g<groups.size();++g) if (groups[g].size()>=3)
        for (Id i=0;i<groups[g].size();++i) {
            Id x=groups[g][i];
            if (result->group_of.at(x)>=0) throw std::invalid_argument("overlapping DP groups");
            result->group_of[x]=int(g); result->local_of[x]=i;
        }
    DenseForest own;
    if (!existing) {
        bool ok;
        if constexpr (std::is_same_v<Genes,CompactGenes>)
            ok=make_dense_forest(CompactGeneTrees(genes),n,cfg.threads,own);
        else ok=make_dense_forest(HeldGeneTrees(genes),n,cfg.threads,own);
        if (!ok) return nullptr; // exact legacy restriction for nonbinary genes
        existing=&own;
    }
    const DenseForest &forest=*existing;
    using namespace partition_distribution;
    sweep(forest.trees(),cfg,[&](size_t t) { return forest.offsets[t+1]-forest.offsets[t]; },
        [&](size_t t,Scratch &s) {
            const uint64_t first=forest.offsets[t],count=forest.offsets[t+1]-first;
            return distribute(forest.species.data()+first,forest.gaps.data()+first,count,*result,s);
        },[&](size_t,Run &run) {
            auto &input=result->groups[run.group];
            if (!input.genes.append(run.tree)) throw std::logic_error("nonbinary packed DP gene");
            input.leaves->species.insert(input.leaves->species.end(),run.tree.leaves.begin(),run.tree.leaves.end());
            input.leaves->offsets.push_back(input.leaves->species.size());
        });
    // append() sets one bits only. As with read_compact_genes, provision the
    // trailing zero words too (all-speciation groups have no set event bit).
    for (auto &input:result->groups) {
        input.genes.shape.resize((input.genes.node_off.back()+63)/64,0);
        input.genes.events.resize((input.genes.inner_off.back()+63)/64,0);
    }
    sweep(components.size(),cfg,[&](size_t c) { return components.leaves(c); },
        [&](size_t c,Scratch &s) {
            thread_local Tree tree;
            thread_local std::vector<Id> species;
            thread_local std::vector<uint32_t> gaps;
            if (!dense_placement_detail::flatten(components.tree(c,tree),n,species,gaps))
                throw std::logic_error("nonbinary DP component");
            return distribute(species,gaps.data(),species.size(),*result,s);
        },[&](size_t c,Run &run) { append_component(result->groups[run.group],run.tree,Id(c)); });
    log(cfg,"S3 partition DP distribution: one leaf sweep per original gene and DISCO component; compact group streams");
    return result;
}

struct LocalPartitionComponents {
    const PartitionInput &input;
    const CompactComponents &original;
    const PartitionInputs &all;
    Id group;
    size_t taxa;
    size_t size() const { return input.components.size(); }
    const Tree &tree(size_t c,Tree &scratch) const { return input.components.tree(c,scratch); }
    void restricted(size_t c,const std::vector<int> &map,Tree &out) const {
        input.components.restricted(c,map,out);
    }
    void missing(size_t c,const std::vector<Id> &,const std::vector<int> &,Bits &out) const {
        out.clear();
        thread_local std::vector<uint8_t> state;
        state.assign(taxa,0);
        const Id source=input.source.at(c);
        const uint64_t base=original.positions->offsets[original.scope_tree[source]];
        for (uint64_t at=base+original.scope_lo[source];at<base+original.scope_hi[source];++at) {
            const Id x=original.positions->species[at];
            if (all.group_of[x]==int(group)) state[all.local_of[x]]=1;
        }
        for (uint64_t at=input.components.leaf_off[c];at<input.components.leaf_off[c+1];++at)
            state[input.components.taxa[at]]=0;
        for (Id x=0;x<taxa;++x) if (state[x]) {
            if (out.size()<=x/64) out.resize(x/64+1,0);
            out[x/64]|=uint64_t(1)<<(x&63);
        }
    }
};

struct PreparedPartitionDP {
    Registry registry;
    Observations observed;
    CandidateSpace candidates;
    double observations=0,candidate_seconds=0;
    PreparedPartitionDP(size_t n,Intersection mode):observed(mode),candidates(n,mode) {}
};
std::unique_ptr<PreparedPartitionDP> prepare_partition_dp(PartitionInputs &all,Id group,
    const CompactComponents &original,const Registry &registry,
    const std::vector<Id> &selected,const Config &cfg) {
    auto &input=all.groups.at(group);
    auto prepared=std::make_unique<PreparedPartitionDP>(selected.size(),cfg.intersection);
    auto start=std::chrono::steady_clock::now();
    for (Id x:selected) prepared->registry.add(registry.names.at(x));
    prepared->observed=build_observations(CompactGeneTrees(input.genes),cfg.intersection,cfg.threads);
    prepared->observed.sets.freeze();
    input.genes=CompactGenes{}; input.leaves.reset();
    prepared->observations=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    start=std::chrono::steady_clock::now();
    std::vector<Id> identity(selected.size()); std::iota(identity.begin(),identity.end(),0);
    backbone_guides(LocalPartitionComponents{input,original,all,group,selected.size()},
                    identity,selected.size(),cfg,&prepared->candidates);
    input.components=CompactComponents{}; std::vector<Id>().swap(input.source);
    prepared->candidate_seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    return prepared;
}
InferenceResult finish_partition_dp(PreparedPartitionDP &prepared,const Config &cfg) {
    // Cross-tree CUDA and weights have one owner. Small-group CPU preparation
    // can run concurrently without competing device allocations or log order.
    log(cfg,"S3 backbone restriction and observations: "+std::to_string(prepared.observations)+" s");
    auto start=std::chrono::steady_clock::now();
    if (cfg.cross_tree) prepared.candidates.add_cross(cfg);
    prepared.candidates.finalize(); prepared.candidates.freeze();
    prepared.candidate_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    log(cfg,"S3 backbone candidate preparation: "+std::to_string(prepared.candidate_seconds)+" s");
    start=std::chrono::steady_clock::now();
    auto inferred=infer(prepared.candidates,prepared.observed,prepared.registry,cfg);
    s3_elapsed(cfg,"backbone scoring and DP",start);
    return inferred;
}
[[maybe_unused]] InferenceResult distributed_partition_dp(PartitionInputs &all,Id group,
    const CompactComponents &original,const Registry &registry,
    const std::vector<Id> &selected,const Config &cfg) {
    auto prepared=prepare_partition_dp(all,group,original,registry,selected,cfg);
    return finish_partition_dp(*prepared,cfg);
}

template <class Genes>
size_t attach_partition_dps(GreedyTree &tree,const Genes &genes,
    const CompactComponents &components,const Registry &registry,
    const std::vector<std::vector<Id>> &groups,const std::vector<Id> &edges,
    const Config &cfg,const DenseForest *forest=nullptr) {
    auto start=std::chrono::steady_clock::now();
    auto inputs=distribute_partition_inputs(genes,components,groups,registry.size(),cfg,forest);
    s3_elapsed(cfg,"partition DP compact distribution",start);
    size_t count=0,largest_wave=0;
    const size_t budget=std::clamp(available_memory_bytes()/16,size_t(16)<<20,size_t(1)<<30);
    for (Id first=0;first<edges.size();) {
        Id end=first;
        size_t charge=0,jobs=0;
        while (end<edges.size()) {
            const size_t m=groups[end].size();
            // >=64-species similarities can use CUDA: prepare those alone on
            // the caller with the normal inner workers and device ownership.
            if (!inputs || m>=64) { if (end==first) ++end; break; }
            if (m>=3) {
                const auto &p=inputs->groups[end];
                size_t cost=128*(p.leaves->species.size()+p.components.taxa.size())+16*m*m;
                if (end>first && (jobs>=size_t(std::max(1,cfg.threads)) ||
                                   cost>budget-std::min(budget,charge))) break;
                charge+=cost; ++jobs;
            }
            ++end;
        }
        std::vector<std::unique_ptr<PreparedPartitionDP>> ready(end-first);
        if (inputs) {
            const bool cooperative=end-first==1 && groups[first].size()>=64;
            Config local=cfg; local.quiet=true;
            if (!cooperative) local.threads=1; // no nested executor starvation
            parallel_for(end-first,cooperative?1:cfg.threads,[&](size_t i) {
                Id g=first+Id(i);
                if (groups[g].size()>=3)
                    ready[i]=prepare_partition_dp(*inputs,g,components,registry,groups[g],local);
            });
            largest_wave=std::max(largest_wave,jobs);
        }
        for (Id g=first;g<end;++g) {
            if (groups[g].empty()) continue;
            ++count;
            Id root;
            if (!ready[g-first])
                root=partition_triplet_dp(tree,genes,components,registry,groups[g],cfg);
            else {
                log(cfg,"S3 partition triplet DP: "+std::to_string(groups[g].size())+" taxa");
                auto inferred=finish_partition_dp(*ready[g-first],cfg);
                ready[g-first].reset();
                root=append_partition(tree,inferred.tree,groups[g]);
            }
            attach_partition(tree,edges[g],root);
        }
        first=end;
    }
    log(cfg,"S3 partition DP preparation: up to "+std::to_string(largest_wave)+
            " independent CPU workspaces per bounded wave; ordered CUDA scoring and attachment");
    return count;
}
