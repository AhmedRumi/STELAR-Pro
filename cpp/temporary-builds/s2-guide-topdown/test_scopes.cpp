#include "scopes.hpp"
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
using namespace stelar;
using namespace stelar::scope_experiment;
namespace {
size_t checks = 0;
void require(bool ok,const std::string &label) {
    ++checks;
    if (!ok) throw std::runtime_error(label);
}
Registry registry(size_t n) {
    Registry r;
    for (size_t i=0;i<n;++i) r.add(std::to_string(i));
    return r;
}
std::vector<Id> rows(size_t n, const std::vector<std::vector<Id>> &prefs = {}) {
    std::vector<Id> result;
    for (Id x=0;x<n;++x) {
        std::vector<Id> row{x};
        for (const auto &p:prefs) if (p[0]==x)
            for (size_t i=1;i<p.size();++i)
                if (std::find(row.begin(),row.end(),p[i])==row.end()) row.push_back(p[i]);
        for(Id a=0;a<n;++a) if(std::find(row.begin(),row.end(),a)==row.end()) row.push_back(a);
        result.insert(result.end(),row.begin(),row.end());
    }
    return result;
}
// Independent tiny reference: materialize all original descendant masks,
// choose cuts, and reconstruct each component directly from original nodes.
// Tests permit minimum 1; the production run retains its four-leaf cutoff.
std::vector<Tree> raw(const Tree &g,size_t minimum) {
    std::vector<Bits> full(g.nodes.size());
    std::vector<Id> cut(g.nodes.size(),none),roots;
    for(Id u:g.postorder()) {
        if(g.nodes[u].child==none) full[u]=singleton(g.nodes[u].taxon);
        else {
            auto c=g.children(u);
            full[u]=set_union(full[c[0]],full[c[1]]);
            if(g.nodes[u].event==DUPLICATION) {
                cut[u]=cardinality(full[c[0]])<cardinality(full[c[1]])?c[0]:c[1];
                roots.push_back(cut[u]);
            }
        }
    }
    roots.push_back(g.root);
    std::vector<Tree> result;
    for(Id root:roots) {
        Tree t;
        std::function<Id(Id)> copy=[&](Id u) {
            if(g.nodes[u].child==none) return t.add_leaf(g.nodes[u].taxon);
            std::vector<Id> children;
            for(Id c:g.children(u)) if(c!=cut[u]) children.push_back(copy(c));
            return children.size()==1?children[0]:t.add_internal(children,g.nodes[u].event);
        };
        t.root=copy(root); t.nodes[t.root].parent=none; t.index();t.scoped=true;
        if(t.leaves.size()>=minimum) result.push_back(std::move(t));
    }
    return result;
}
std::vector<Tree> scopes(const std::string &gene,size_t n,Kind kind,
                         const std::vector<Id> &nearest,const std::string &guide="",
                         size_t minimum=1) {
    auto r=registry(n);
    auto g=parse_newick(gene,r,false,false);
    const auto snapshot=newick(g,r,true);
    auto disco=raw(g,minimum);
    Config cfg;cfg.threads=4;cfg.compute=Config::CPU;cfg.quiet=true;
    Tree s;
    if(kind==Kind::GUIDE_BOUNDED) s=parse_newick(guide,r,false,false);
    adjust_scopes({g},disco,s,nearest,n,cfg,kind,minimum);
    require(snapshot==newick(g,r,true),"original scoring tree mutated");
    if(minimum==4) {
        auto production=decompose({g},n,Scope::LINEAGE,cfg);
        require(production.trees.size()==disco.size(),"production component count");
        for(size_t i=0;i<disco.size();++i)
            require(newick(production.trees[i],r)==newick(disco[i],r),"production raw tree order");
    }
    return disco;
}
void target(const std::vector<Tree> &trees,size_t at,std::initializer_list<Id> expected,
            const std::string &label) {
    Bits wanted;
    for(Id x:expected) wanted=set_union(wanted,singleton(x));
    require(set_union(trees.at(at).taxa(),trees.at(at).missing)==wanted,label);
}
void examples() {
    target(scopes("(((0,1),(0,2))D,2);",4,Kind::GUIDE_BOUNDED,rows(4),
                  "(((0,1),2),3);"),0,{0,1,2},"observed duplication union wins over exclusion");
    target(scopes("(((0,1),(0,1))D,2);",3,Kind::GUIDE_BOUNDED,rows(3),
                  "((0,2),1);"),0,{0,1},"guide extras excluded by original speciation");
    const std::string nested="(((0,1),(0,1))D,((0,1),(2,3)))D;";
    auto guided=scopes(nested,5,Kind::GUIDE_BOUNDED,rows(5),"((0,1),(2,(3,4)));");
    target(guided,0,{0,1},"guide resets at younger duplication");
    target(guided,1,{0,1,2,3,4},"older duplication guide scope");
    target(guided,2,{0,1,2,3,4},"guide global top scaffold");
    auto inherited=scopes(nested,5,Kind::TOP_DOWN,rows(5,{{2,0},{3,0},{4,0}}));
    target(inherited,0,{0,1,2,3,4},"globally lost taxon through nested duplications");
    target(inherited,1,{0,1,2,3,4},"older top-down scope");
    target(scopes("((0,0)D,1);",5,Kind::TOP_DOWN,rows(5,{{2,0},{3,2,1},{4,3,1}})),
           0,{0,2,3,4},"anchor chains stay inside original attachment");
    const std::string filtered="((((0,1),(0,2))D,((0,3),(0,4))D)D,((0,1),(2,3)))D;";
    auto filtered_trees=scopes(filtered,7,Kind::TOP_DOWN,rows(7,{{5,0},{6,0}}),"",4);
    require(filtered_trees.size()==1,"filtered intermediary component");
    target(filtered_trees,0,{0,1,2,3,4,5,6},"filtered parents still route inherited species");
    const std::string leak=
       "(((((0,1),(2,3)),((0,1),(2,3)))D,((4,7),(4,(5,6)))D),"
       "(((0,1),(2,3)),((4,5),(6,(7,8)))))D;";
    auto blocked=scopes(leak,9,Kind::TOP_DOWN,rows(9,{{7,3},{8,4}}));
    target(blocked,0,{0,1,2,3},"cut-out speciation sibling cannot leak into younger copy");
    require(contains(set_union(blocked[2].taxa(),blocked[2].missing),7),
            "outer duplication still admits original sibling taxon");
    // 64-bit word boundaries and high-ID exclusions.
    std::string boundary_guide="(0,64)";
    for(Id x=1;x<70;++x) if(x!=64) boundary_guide="("+boundary_guide+","+std::to_string(x)+")";
    auto boundary=scopes("(((0,64),(0,64))D,69);",70,Kind::GUIDE_BOUNDED,rows(70),
                         boundary_guide+";");
    target(boundary,0,{0,64},"packed word-boundary scope");
    std::cout<<"Scope fixtures passed: "<<checks<<" assertions\n";
}
void reference(const std::string &input,const std::string &output,int threads) {
    Registry r;auto genes=read_trees(input,r,true,false);
    Config cfg;cfg.quiet=true;cfg.compute=Config::CPU;cfg.threads=threads;
    auto base=decompose(genes,r.size(),Scope::LINEAGE,cfg);
    const auto m=triplet_matrix(base.trees,r.size(),cfg,false);
    const auto nearest=sorted_rows(m,cfg);
    const auto guide=upgma(m,cfg);
    std::ofstream out(output);
    out<<"U "<<newick(guide,r)<<"\n";
    for(Kind kind:{Kind::GUIDE_BOUNDED,Kind::TOP_DOWN}) {
        auto trees=base.trees;
        adjust_scopes(genes,trees,guide,nearest,r.size(),cfg,kind);
        out<<"K "<<(kind==Kind::GUIDE_BOUNDED?"guide":"topdown")<<"\n";
        for(auto &t:trees) {
            out<<"R "<<newick(t,r)<<" M";
            for(Id x:members(t.missing)) out<<" "<<x;
            out<<"\n";
            complete_tree(t,nearest,r.size(),true);
            out<<"C "<<newick(t,r)<<"\n";
        }
        CandidateSpace c(r.size());
        add_candidates(c,genes,r,cfg,kind);
        out<<"Q "<<c.sets.records.size()<<" "<<c.splits.size()<<"\n";
        // add_candidates (production S2's half matrix) against these n x n stages.
        CandidateSpace expected(r.size());
        for(const auto &t:trees) if(t.leaves.size()>=3) expected.add_tree(t,false);
        expected.add_tree(guide,false);
        require(c.sets.records.size()==expected.sets.records.size() &&
                c.splits.size()==expected.splits.size(),"half-matrix candidates");
    }
    // The half-matrix stages one by one, with lists short enough to search.
    const auto sim=similarity_matrix(base.trees,r.size(),cfg,false);
    require(sim.values.size()==m.values.size() &&
            std::equal(m.values.begin(),m.values.end(),sim.values.begin()),
            "half matrix equals triplet_matrix");
    require(newick(upgma(SimilarityMatrix(sim),cfg),r)==newick(guide,r),"half-matrix UPGMA");
    for(size_t width:{size_t(1),size_t(3),completion_list_width()}) {
        const auto lists=nearest_lists(sim,cfg,width);
        for(Kind kind:{Kind::GUIDE_BOUNDED,Kind::TOP_DOWN}) {
            auto expected=base.trees,actual=base.trees;
            adjust_scopes(genes,expected,guide,nearest,r.size(),cfg,kind);
            adjust_scopes(genes,actual,guide,lists,sim,r.size(),cfg,kind);
            auto anchors=completion_anchors(actual,sim,lists,true,cfg);
            for(size_t i=0;i<expected.size();++i) {
                require(members(expected[i].missing)==members(actual[i].missing),
                        "scope masks of the half-matrix path");
                complete_tree(expected[i],nearest,r.size(),true);
                complete_tree_anchored(actual[i],anchors[i],r.size(),true);
                require(newick(expected[i],r)==newick(actual[i],r),
                        "completions of the half-matrix path");
            }
        }
    }
    std::cerr<<"Half-matrix scopes, completions, UPGMA and candidates equal the rank-table path\n";
}
}
int main(int argc,char **argv) {
    try {
        examples();
        if(argc>2) reference(argv[1],argv[2],argc>3?std::stoi(argv[3]):4);
    } catch(const std::exception &e) {
        std::cerr<<"Scope test failed: "<<e.what()<<"\n";return 1;
    }
}
