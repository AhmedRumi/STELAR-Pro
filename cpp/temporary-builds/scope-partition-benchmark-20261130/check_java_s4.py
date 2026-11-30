#!/usr/bin/env python3
"""Compare both native scope pipelines with the saved corrected Java S4 overlay."""
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "cpp/test"))
from parity import cluster_set, score, topology


def main():
    work = HERE / "validation/java-s4"
    work.mkdir(parents=True, exist_ok=True)
    dataset = ROOT.parent / "data/sim200_500/sim200_dup1_loss1"
    original = dataset / "stelar-astral-first10-20261020/01/input_species_labels.tre"
    sample = work / "first20-species-mapped.trees"
    sample.write_text("\n".join(original.read_text().splitlines()[:20]) + "\n")
    reference = ROOT.parent / "data/sim200_500/stelar-s4-scope-extended-first250-20261128"
    classes = str(reference / "classes") + ":" + str(ROOT / "build")
    findings = []

    def run(folder, command):
        folder.mkdir(exist_ok=True)
        output, clusters = folder / "species.tree", folder / "clusters.txt"
        command = [*command, "--input", str(sample), "--output", str(output),
                   "--no-cross-tree-splits", "--dump-clusters", str(clusters)]
        (folder / "command.json").write_text(json.dumps(command, indent=2) + "\n")
        with (folder / "terminal.log").open("w") as log:
            subprocess.run(command, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT,
                           check=True, timeout=180)
        return dict(topology=topology(output.read_text()), clusters=cluster_set(clusters),
                    score=score((folder / "terminal.log").read_text()))

    for mode in ("guide-bounded", "top-down"):
        java = run(work / (mode + "-java"),
                   ["java", "-Xmx2g", f"-Dstelarpro.home={ROOT}",
                    f"-Dstelarpro.experimental.s4.scope={mode}", "-cp", classes,
                    "stelarx.Main", "--search-space", "S4", "--cpu", "--threads", "4"])
        binary = ROOT / "cpp/temporary-builds/s2-guide-topdown/bin" / ("stelar-pro-cpp-s2-" + mode)
        for backend, threads in (("cpu", "1"), ("cpu", "4"), ("gpu-strict", "4")):
            native = run(work / f"{mode}-{backend}-{threads}",
                         [str(binary), "--search-space", "s2", "--" + backend,
                          "--threads", threads])
            assert java == native, f"Java/native candidate/topology/score mismatch: {mode} {backend} {threads}"
            findings.append(dict(mode=mode, backend=backend, threads=int(threads),
                                 exact_rooted_topology=True, exact_candidate_clades=True,
                                 final_score=native["score"], candidate_count=len(native["clusters"])))
    (work / "parity.json").write_text(json.dumps(findings, indent=2) + "\n")
    print(json.dumps(findings, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
