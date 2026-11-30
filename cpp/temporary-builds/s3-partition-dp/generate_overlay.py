#!/usr/bin/env python3
"""Generate the isolated experiment; reject unexpected production edits."""
import hashlib
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "src" / "s6.cpp"


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise RuntimeError("Production s6.cpp changed: expected exactly one overlay anchor")
    return text.replace(old, new, 1)


def generate():
    source = SOURCE.read_text()
    helper = (HERE / "partition_dp.inc").read_text()
    source = replace_once(source, "\n} // namespace\n\nstd::vector<Tree> generate_s6(",
                          "\n" + helper + "\n} // namespace\n\nstd::vector<Tree> generate_s6(")
    backbone = '''            Registry subset;
            for (Id taxon : selected)
                subset.add(registry.names[taxon]);
            std::vector<Tree> restricted_genes = restrict_genes(genes, selected, n);
            std::vector<Tree> guides = backbone_guides(disco.trees, selected, n, cfg);
            CandidateSpace candidates(m, cfg.intersection);
            for (const Tree &guide : guides)
                candidates.add_tree(guide, true);
            if (cfg.cross_tree)
                candidates.add_cross(cfg);
            candidates.finalize();
            Observations backbone_observed = build_observations(restricted_genes, cfg.intersection);
            InferenceResult inferred = infer(candidates, backbone_observed, subset, cfg);
            tree.import(inferred.tree, selected);'''
    source = replace_once(source, backbone, '''            InferenceResult inferred = subset_triplet_dp(
                genes, disco.trees, registry, selected, cfg);
            tree.import(inferred.tree, selected);''')
    source = replace_once(source,
                          "        std::vector<Matrix> matrices = partition_matrices(disco.trees, groups, n, cfg);\n",
                          "        // Keep only one restricted group forest/DP workspace live.\n")
    source = replace_once(source,
                          "            Id partition = group_upgma(tree, groups[i], matrices[i]);\n            matrices[i] = Matrix();",
                          "            Id partition = partition_triplet_dp(tree, genes, disco.trees,\n"
                          "                                                registry, groups[i], cfg);")
    source = replace_once(source,
                          '    JavaRandom random(cfg.seed);',
                          '    log(cfg, "Temporary S3: partition trees use subset-local triplet DP");\n'
                          '    JavaRandom random(cfg.seed);')
    digest = hashlib.sha256(SOURCE.read_bytes()).hexdigest()
    return "// Generated temporary overlay of s6.cpp SHA256 " + digest + "\n" + source


if __name__ == "__main__":
    target = pathlib.Path(sys.argv[1])
    generated = generate()
    if not target.exists() or target.read_text() != generated:
        target.write_text(generated)
