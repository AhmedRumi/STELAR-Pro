#!/usr/bin/env python3
"""Fast tagged-fixture checks, separate from all timed dataset runs."""
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "cpp/test"))
from parity import cluster_set, score, topology


def main():
    work = HERE / "validation/cli-flags"
    work.mkdir(parents=True, exist_ok=True)
    fixture = ROOT / "cpp/test/fixtures/s4_scopes.trees"
    results = []

    def run(binary, mode, label, gpu, flags, expected_error=False):
        folder = work / label
        folder.mkdir(exist_ok=True)
        tree, clusters = folder / "tree.tre", folder / "clades.tsv"
        command = [str(binary), "--search-space", mode, "--tagged-input",
                   "--input", str(fixture), "--output", str(tree), "--threads", "4",
                   "--dump-clusters", str(clusters), "--gpu-strict" if gpu else "--cpu", *flags]
        with (folder / "terminal.log").open("w") as stream:
            completed = subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT,
                                       cwd=ROOT, check=False, timeout=60)
        if expected_error:
            assert completed.returncode == 2
            assert "--exhaustive applies to s2" in (folder / "terminal.log").read_text()
            results.append(dict(label=label, command=command, expected_rejection=True, passed=True))
            return None
        assert completed.returncode == 0, f"See {folder / 'terminal.log'}"
        results.append(dict(label=label, command=command, passed=True))
        return (topology(tree.read_text()), cluster_set(clusters),
                score((folder / "terminal.log").read_text()))

    production = ROOT / "cpp/bin/stelar-pro-cpp"
    for exhaustive in (False, True):
        for cross in (False, True):
            flags = (["--exhaustive"] if exhaustive else []) + [
                "--cross-tree-splits" if cross else "--no-cross-tree-splits"]
            key = f"exhaustive{int(exhaustive)}-cross{int(cross)}"
            baseline = run(production, "s2", "production-" + key, False, flags)
            for variant in ("guide-bounded", "top-down"):
                binary = ROOT / "cpp/temporary-builds/s2-guide-topdown/bin" / (
                    "stelar-pro-cpp-s2-" + variant)
                cpu = run(binary, "s2", variant + "-cpu-" + key, False, flags)
                gpu = run(binary, "s2", variant + "-gpu-" + key, True, flags)
                assert cpu == gpu, f"CPU/CUDA mismatch: {variant} {key}"
                if exhaustive:
                    assert cpu == baseline, f"Exhaustive override differs: {variant} {key}"
            # The isolated s3 keeps the exact production <=100-species fallback.
            binary = ROOT / "cpp/temporary-builds/s3-partition-dp/bin/stelar-pro-cpp-s3-partition-dp"
            if exhaustive:
                # Validation precedes taxon-count fallback: exhaustive remains s2-only.
                run(production, "s3", "production-s3-reject-" + key, False, flags, True)
                run(binary, "s3", "partition-dp-reject-" + key, True, flags, True)
            else:
                assert run(binary, "s3", "partition-dp-fallback-" + key, True, flags) == baseline
    (work / "results.json").write_text(json.dumps(results, indent=2) + "\n")
    print(f"PASS: {len(results)} CLI checks; independent cross/exhaustive switches, CPU/CUDA parity, exhaustive override and s3 small-taxon fallback")


if __name__ == "__main__":
    main()
