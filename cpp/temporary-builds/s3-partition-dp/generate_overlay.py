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
    source = replace_once(source, "\n} // namespace\n\nnamespace {\n// owned: the caller's gene trees",
                          "\n" + helper + "\n} // namespace\n\nnamespace {\n// owned: the caller's gene trees")
    source = replace_once(
        source,
        "        std::vector<Matrix> matrices = partition_matrices(disco, groups, n, cfg);\n"
        '        s3_elapsed(cfg, "partition matrix accumulation", start);\n'
        "        start = std::chrono::steady_clock::now();\n"
        "        const size_t nonempty = attach_partition_groups(tree, groups, edges, matrices, cfg);\n"
        "        std::vector<Matrix>().swap(matrices);",
        "        // Each partition DP releases its restricted forest before scoring.\n"
        "        size_t nonempty = 0;\n"
        "        for (size_t i = 0; i < edges.size(); ++i) {\n"
        "            if (groups[i].empty())\n"
        "                continue;\n"
        "            ++nonempty;\n"
        "            const Id partition =\n"
        "                compact ? partition_triplet_dp(tree, compact_genes, disco, registry, groups[i], cfg)\n"
        "                        : partition_triplet_dp(tree, genes, disco, registry, groups[i], cfg);\n"
        "            attach_partition(tree, edges[i], partition);\n"
        "        }")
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
