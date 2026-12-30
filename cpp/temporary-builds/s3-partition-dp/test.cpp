#include "build/s6.cpp"
#include "probe.hpp"
#include <cassert>
#include <iostream>
#include <set>
using namespace stelar;

namespace {
std::string balanced(Id first, Id end) {
    if (first + 1 == end)
        return "s" + std::to_string(first);
    Id middle = first + (end - first) / 2;
    return "(" + balanced(first, middle) + "," + balanced(middle, end) + ")S";
}

Score rescore(const Tree &tree, const Observations &observed) {
    SetPool sets;
    std::vector<Id> mapped(tree.nodes.size(), none);
    Score total = 0;
    for (Id id : tree.postorder()) {
        const Node &node = tree.nodes[id];
        if (node.child == none)
            mapped[id] = sets.intern(singleton(node.taxon));
        else {
            auto children = tree.children(id);
            assert(children.size() == 2);
            Id left = mapped[children[0]], right = mapped[children[1]];
            total += split_weight(sets, left, right, observed);
            mapped[id] = sets.intern(set_union(sets.bits(left), sets.bits(right)));
        }
    }
    return total;
}

InferenceResult restricted_oracle(const std::vector<Tree> &genes,
                                  const std::vector<Tree> &components,
                                  const Registry &registry, const std::vector<Id> &selected,
                                  const Config &cfg) {
    Registry subset;
    std::vector<int> map(registry.size(), -1);
    for (Id i = 0; i < selected.size(); ++i) {
        map.at(selected[i]) = static_cast<int>(i);
        subset.add(registry.names[selected[i]]);
    }
    std::vector<Tree> restricted_genes, restricted_components;
    for (const Tree &gene : genes) {
        Tree restricted = restrict_tree(gene, map);
        if (restricted.root != none)
            restricted_genes.push_back(std::move(restricted));
    }
    for (const Tree &source : components) {
        Tree tree = restrict_tree(source, map);
        if (tree.root == none)
            continue;
        Bits missing;
        for (Id local = 0; local < selected.size(); ++local)
            if (contains(source.missing, selected[local]))
                missing = set_union(missing, singleton(local));
        tree.scoped = true;
        tree.missing = std::move(missing);
        if (tree.leaves.size() + cardinality(tree.missing) >= 3)
            restricted_components.push_back(std::move(tree));
    }
    // Build the guide matrix before completing proposals, as in the backbone.
    Matrix matrix = triplet_matrix(restricted_components, selected.size(), cfg,
                                   selected.size() >= 64);
    auto rows = sorted_rows(matrix, cfg);
    CandidateSpace candidates(selected.size(), cfg.intersection);
    for (Tree &component : restricted_components) {
        if (cardinality(component.missing))
            complete_tree(component, rows, selected.size(), true);
        if (component.leaves.size() >= 3)
            candidates.add_tree(component, false);
    }
    candidates.add_tree(upgma(std::move(matrix), cfg), false);
    if (cfg.cross_tree)
        candidates.add_cross(cfg);
    candidates.finalize();
    Observations observed = build_observations(restricted_genes, cfg.intersection, cfg.threads);
    auto result = infer(candidates, observed, subset, cfg);
    assert(result.score == rescore(result.tree, observed));
    return result;
}

void check_groups(const Config &cfg) {
    Registry registry;
    auto gene = parse_newick("((((a,b)S,(a,c)S)D,d)S,(e,f)S)S;", registry);
    std::vector<Tree> genes{gene, gene};
    auto disco = decompose(genes, registry.size(), Scope::DUPLICATION, cfg);
    auto compact = compact_disco(genes, registry.size(), Scope::DUPLICATION, "S3", cfg);
    const auto initial = newick(genes[0], registry, true);
    const auto component_initial = newick(disco.trees[0], registry, true);
    for (auto selected : std::vector<std::vector<Id>>{{0, 1, 2}, {2, 4, 0, 5}, {5, 4, 3, 2, 1, 0}}) {
        auto observed = subset_triplet_dp(genes, compact, registry, selected, cfg);
        auto expected = restricted_oracle(genes, disco.trees, registry, selected, cfg);
        Registry local;
        for (Id id : selected)
            local.add(registry.names[id]);
        assert(observed.score == expected.score);
        assert(observed.scored == expected.scored);
        assert(newick(observed.tree, local) == newick(expected.tree, local));
        assert(observed.tree.binary());
        assert(cardinality(observed.tree.taxa()) == selected.size());
        GreedyTree attached(registry.size());
        Id old_root = attached.leaf(3);
        attached.root = old_root;
        Id result = partition_triplet_dp(attached, genes, compact, registry, selected, cfg);
        assert(attached.root == old_root);
        attached.root = result;
        attached.refresh();
        assert(attached.leaves.size() == selected.size());
    }
    std::vector<Tree> empty;
    const CompactComponents no_components;
    std::vector<Id> selected{0, 1, 2};
    auto zero = subset_triplet_dp(empty, no_components, registry, selected, cfg);
    assert(zero.score == 0 && zero.tree.binary() && zero.tree.leaves.size() == 3);
    GreedyTree tiny(registry.size());
    Id one = partition_triplet_dp(tiny, empty, no_components, registry, {2}, cfg);
    Id two = partition_triplet_dp(tiny, empty, no_components, registry, {4, 5}, cfg);
    assert(tiny.nodes[one].taxon == 2);
    assert(tiny.nodes[two].left != none && tiny.nodes[two].right != none);
    assert(newick(genes[0], registry, true) == initial);
    assert(newick(disco.trees[0], registry, true) == component_initial);

    // Candidate construction must admit synthetic completion joins like S2.
    Tree completed = parse_newick("(a,b)S;", registry, false);
    completed.scoped = true;
    completed.missing = singleton(registry.find("c"));
    auto rows = sorted_rows(Matrix(registry.size()), cfg);
    complete_tree(completed, rows, registry.size(), true);
    CandidateSpace tagged(registry.size()), all(registry.size());
    tagged.add_tree(completed, true);
    all.add_tree(completed, false);
    assert(all.splits.size() > tagged.splits.size());
}

void check_prepartition(const Config &cfg) {
    Registry registry;
    std::vector<Tree> genes;
    genes.push_back(parse_newick(balanced(0, 129) + ";", registry));
    genes.push_back(parse_newick("((" + balanced(0, 24) + "," + balanced(0, 16) + ")D," +
                                 balanced(24, 129) + ")S;", registry));
    auto expected = production_prepared_round(genes, registry, cfg);
    auto disco = compact_disco(genes, registry.size(), Scope::DUPLICATION, "S3", cfg);
    auto observed = build_observations(genes, cfg.intersection, cfg.threads);
    auto inferred = subset_triplet_dp(genes, disco, registry, expected.selected, cfg);
    GreedyTree tree(registry.size());
    tree.import(inferred.tree, expected.selected);
    assert(newick(tree.export_tree(), registry) == newick(expected.backbone, registry));
    JavaRandom rng(cfg.seed);
    std::vector<Id> order(registry.size());
    std::iota(order.begin(), order.end(), 0);
    rng.shuffle(order);
    auto edges = tree.preorder;
    std::vector<Id> edge_id(tree.nodes.size(), none);
    std::vector<std::vector<Id>> groups(edges.size());
    for (Id i = 0; i < edges.size(); ++i)
        edge_id[edges[i]] = i;
    std::unique_ptr<CudaFocus> gpu;
    if (cfg.compute == Config::GPU)
        gpu = make_cuda_focus(observed, registry.size(), cfg);
    for (size_t at = expected.selected.size(); at < order.size(); ++at) {
        Id taxon = order[at];
        Focus focused = gpu ? gpu->focus(taxon, tree.leaves)
                            : cpu_focus(observed, registry.size(), taxon, tree.leaves);
        Id edge = locate(tree, taxon, focused, rng);
        groups[edge_id[edge]].push_back(taxon);
    }
    assert(groups == expected.groups);
    Config serial = cfg;
    serial.threads = 1;
    serial.rounds = 2;
    auto single = generate_s6(genes, registry, serial);
    Config parallel = serial;
    parallel.threads = 4;
    auto multi = generate_s6(genes, registry, parallel);
    // the rvalue entry restricts compact gene trees for every partition DP
    auto released = generate_s6(std::vector<Tree>(genes), registry, parallel);
    assert(single.size() == 2 && multi.size() == 2 && released.size() == 2);
    for (size_t i = 0; i < single.size(); ++i) {
        assert(single[i].binary());
        assert(single[i].leaves.size() == registry.size());
        assert(cardinality(single[i].taxa()) == registry.size());
        assert(newick(single[i], registry) == newick(multi[i], registry));
        assert(newick(single[i], registry) == newick(released[i], registry));
        assert(rescore(single[i], observed) == rescore(multi[i], observed));
    }
    if (cfg.compute == Config::GPU) {
        Config cpu = serial;
        cpu.compute = Config::CPU;
        cpu.gpu_strict = false;
        auto reference = generate_s6(genes, registry, cpu);
        for (size_t i = 0; i < single.size(); ++i) {
            assert(newick(single[i], registry) == newick(reference[i], registry));
            assert(rescore(single[i], observed) == rescore(reference[i], observed));
        }
    }
}

void check_distribution(const Config &cfg) {
    Registry registry;
    std::vector<Tree> genes{
        parse_newick(balanced(0,129)+";",registry),
        parse_newick("(("+balanced(0,47)+","+balanced(0,23)+")D,"+balanced(47,129)+")S;",registry),
        parse_newick("(((s3,s7)S,(s3,s18)S)D,(s64,s128)S)S;",registry)};
    std::string comb="s0";
    for (Id x=1;x<129;++x) comb="("+comb+",s"+std::to_string(x)+")S";
    genes.push_back(parse_newick(comb+";",registry));
    const size_t n=registry.size();
    const std::vector<std::vector<Id>> groups{{18,7,3},{128,64,0,19,41},{4,9},{6},{2,1,127}};
    const auto original=compact_disco(genes,n,Scope::DUPLICATION,"test",cfg);
    for (bool packed:{false,true}) {
        CompactGenes compact;
        assert(CompactGenes::build(genes,LeafSpecies::of(genes),compact));
        auto inputs=packed?distribute_partition_inputs(compact,original,groups,n,cfg)
                          :distribute_partition_inputs(genes,original,groups,n,cfg);
        assert(inputs);
        for (Id g=0;g<groups.size();++g) {
            const auto &selected=groups[g];
            if (selected.size()<3) continue;
            std::vector<int> map(n,-1);
            Registry local;
            for (Id i=0;i<selected.size();++i) { map[selected[i]]=i; local.add(registry.names[selected[i]]); }
            auto restricted=restrict_genes(genes,selected,n,cfg.threads);
            const auto &input=inputs->groups[g];
            assert(input.genes.size()==restricted.size());
            for (size_t t=0;t<restricted.size();++t) {
                Tree actual; input.genes.tree(t,actual);
                assert(newick(actual,local,true)==newick(restricted[t],local,true));
            }
            LocalPartitionComponents component{input,original,*inputs,g,selected.size()};
            size_t count=0;
            std::vector<Id> identity(selected.size()); std::iota(identity.begin(),identity.end(),0);
            for (size_t c=0;c<original.size();++c) {
                Tree expected; original.restricted(c,map,expected);
                if (expected.root==none) continue;
                assert(input.source.at(count)==c);
                Tree actual; component.tree(count,actual);
                assert(newick(actual,local,true)==newick(expected,local,true));
                Bits a,b; original.missing(c,selected,map,a);
                component.missing(count,identity,std::vector<int>{},b);
                assert(members(a)==members(b));
                ++count;
            }
            assert(count==component.size());
            auto expected=subset_triplet_dp(genes,original,registry,selected,cfg);
            auto actual=distributed_partition_dp(*inputs,g,original,registry,selected,cfg);
            assert(actual.score==expected.score && actual.scored==expected.scored);
            assert(newick(actual.tree,local)==newick(expected.tree,local));
            assert(inputs->groups[g].genes.size()==0 && inputs->groups[g].components.size()==0);
        }
    }
    // Nonbinary original genes take exact restrict_tree rather than guessing
    // a binary event tag for a multifurcation.
    auto polytomy=parse_newick("(s0,s1,s2)S;",registry);
    assert(!distribute_partition_inputs(std::vector<Tree>{polytomy},original,groups,n,cfg));
}

void check_large_groups(const Config &cfg) {
    Registry registry;
    std::vector<Tree> genes{parse_newick(balanced(0,131)+";",registry),
        parse_newick("("+balanced(0,131)+","+balanced(0,23)+")D;",registry)};
    auto components=compact_disco(genes,registry.size(),Scope::DUPLICATION,"test",cfg);
    GreedyTree actual(registry.size()),expected(registry.size());
    auto start=[](GreedyTree &tree) {
        Id left=tree.leaf(129),right=tree.leaf(130);
        tree.root=tree.joint(left,right); tree.refresh();
    };
    start(actual); start(expected);
    const auto edges=actual.preorder;
    std::vector<std::vector<Id>> groups(edges.size());
    for (Id x=0;x<65;++x) groups[0].push_back(x);
    for (Id x=65;x<129;++x) groups[1].push_back(x);
    assert(attach_partition_dps(actual,genes,components,registry,groups,edges,cfg)==2);
    for (Id g=0;g<groups.size();++g) if (!groups[g].empty()) {
        Id root=partition_triplet_dp(expected,genes,components,registry,groups[g],cfg);
        attach_partition(expected,edges[g],root);
    }
    actual.refresh(); expected.refresh();
    assert(newick(actual.export_tree(),registry)==newick(expected.export_tree(),registry));
}
} // namespace

int main(int argc, char **argv) {
    Config cfg;
    cfg.mode = 3;
    cfg.compute = argc > 1 && std::string(argv[1]) == "--gpu" ? Config::GPU : Config::CPU;
    cfg.gpu_strict = cfg.compute == Config::GPU;
    cfg.quiet = true;
    cfg.threads = 4;
    cfg.seed = -17;
    for (auto mode:{Intersection::I1,Intersection::I2}) {
        cfg.intersection=mode;
        for (bool cross:{false,true}) {
            cfg.cross_tree=cross;
            check_groups(cfg);
            check_distribution(cfg);
            check_large_groups(cfg);
            check_prepartition(cfg);
        }
    }
    std::cout << "Partition-DP: restricted oracle, original-only evidence, completion joins, "
                 "one-pass event-tag/mask parity, 64/65-species groups, I1/I2, "
                 "tiny/zero-evidence groups, input immutability, unchanged backbone/placements, released gene trees, "
                 "1/4-worker determinism and CPU/GPU parity passed\n";
}
