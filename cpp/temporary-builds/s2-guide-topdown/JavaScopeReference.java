import stelarx.completion.*;
import stelarx.pro.*;
import stelarx.taxon.TaxonRegistry;
import stelarx.tree.*;
import stelarx.util.Threading;
import java.io.PrintWriter;
import java.util.List;
public final class JavaScopeReference {
    public static void main(String[] args) throws Exception {
        Threading.start(Integer.parseInt(args[2]));
        try (PrintWriter out=new PrintWriter(args[1])) {
            TaxonRegistry registry=new TaxonRegistry();
            List<Tree> genes=TreeParser.parseGeneTrees(args[0],registry);
            int n=registry.size();
            var base=DiscoDecomposer.decomposeAll(genes,n,0,4,true);
            var matrix=SimilarityMatrixBuilder.buildTripletCPU(base.trees(),n);
            SortedRows rows=SortedRowsBuilder.build(matrix);
            Tree guide=UPGMAClusterer.build(matrix,0);
            out.println("U "+guide.toNewick(registry));
            for (String kind:List.of("guide","topdown")) {
                var d=DiscoDecomposer.decomposeAll(genes,n,0,4,true);
                if(kind.equals("guide")) GuideBoundedScopedProposals.adjust(genes,d.trees(),guide,n);
                else LossAwareScopedProposals.adjust(genes,d.trees(),rows,n);
                out.println("K "+kind);
                for(Tree tree:d.trees()) {
                    out.print("R "+tree.toNewick(registry)+" M");
                    long[] words=((DiscoDecomposer.ScopedTree)tree).missingWords();
                    for(int x=0;x<n;++x) if(x/64<words.length&&(words[x/64]&(1L<<(x%64)))!=0)
                        out.print(" "+x);
                    out.println();
                    var completed=ScopedTreeCompleter.prepare(rows,List.of(tree),n).completeBatch(List.of(tree));
                    out.println("C "+completed.get(0).toNewick(registry));
                }
            }
        } finally {Threading.shutdown();}
    }
}
