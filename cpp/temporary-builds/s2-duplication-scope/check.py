#!/usr/bin/env python3
"""Validate the experimental dispatch, flags, CPU/CUDA and archived Java parity."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "cpp/test"))
from parity import cluster_set, score, topology


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=HERE / "validation")
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    cpu = HERE / "bin/stelar-pro-cpp-s2-duplication-cpu"
    gpu = HERE / "bin/stelar-pro-cpp-s2-duplication"
    production = ROOT / "cpp/bin/stelar-pro-cpp"
    production_hash = digest(production)
    fixture = ROOT / "cpp/test/fixtures/s4_scopes.trees"
    results = []

    def run(name, binary, flags, threads=4, source=fixture, tagged=True):
        folder = work / name
        folder.mkdir(exist_ok=True)
        output, clusters = folder / "species.tree", folder / "clusters.tsv"
        command = [str(binary), "-i", str(source), "-o", str(output), "--search-space", "s2",
                   "--threads", str(threads), "--dump-clusters", str(clusters), *flags]
        if tagged:
            command.append("--tagged-input")
        with (folder / "terminal.log").open("w") as log:
            subprocess.run(command, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT,
                           check=True, timeout=180)
        log = (folder / "terminal.log").read_text()
        stats = json.loads(Path(str(output) + ".stats.json").read_text())
        return dict(topology=topology(output.read_text()), score=score(log),
                    clusters=cluster_set(clusters), scored=stats["scored_splits"], log=log)

    def equal(a, b):
        return all(a[key] == b[key] for key in ("topology", "score", "clusters", "scored"))

    for name, flags in (("local", []), ("cross", ["--cross-tree-splits"]),
                        ("exhaustive", ["--exhaustive"]),
                        ("exhaustive-cross", ["--exhaustive", "--cross-tree-splits"])):
        one = run(name + "-cpu1", cpu, ["--cpu", *flags], threads=1)
        many = run(name + "-cpu4", cpu, ["--cpu", *flags])
        device = run(name + "-gpu", gpu, ["--gpu-strict", *flags])
        assert equal(one, many) and equal(one, device), name
        if "--exhaustive" in flags:
            reference = run(name + "-production", production, ["--gpu-strict", *flags])
            assert equal(device, reference), "exhaustive must preserve production behavior"
        results.append(dict(check=name, cpu_threads_and_gpu_equal=True, score=one["score"],
                            scored_splits=one["scored"]))

    strict = run("strict-production", production, ["--gpu-strict"])
    duplication = run("local-gpu", gpu, ["--gpu-strict"])
    inserted = lambda log: int(re.search(r"; (\d+) leaves inserted;", log).group(1))
    assert inserted(duplication["log"]) > inserted(strict["log"])
    overridden = run("cross-explicit-off", gpu,
                     ["--gpu-strict", "--cross-tree-splits", "--no-cross-tree-splits"])
    assert equal(overridden, duplication), "explicit cross-tree off override"
    results.append(dict(check="production-default-and-cross-override", passed=True,
                        strict_inserted=inserted(strict["log"]),
                        duplication_inserted=inserted(duplication["log"])))

    dataset = ROOT.parent / "data/sim200_500/sim200_dup1_loss1"
    source = dataset / "stelar-astral-first10-20261020/01/input_species_labels.tre"
    archive = dataset / "stelar-s4-s6-duplication-scope-20261118/01/S4-duplication"
    real = run("real-r1", gpu, ["--gpu-strict"], threads=28, source=source, tagged=False)
    archived_log = (archive / "terminal.log").read_text()
    assert real["topology"] == topology((archive / "species_tree.tre").read_text())
    assert real["score"] == score(archived_log) == 433606668
    assert real["scored"] == 72449
    results.append(dict(check="archived-java-duplication-r1", rooted_topology_equal=True,
                        score=real["score"], scored_splits=real["scored"]))
    assert digest(production) == production_hash, "production executable changed"
    (work / "results.json").write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
