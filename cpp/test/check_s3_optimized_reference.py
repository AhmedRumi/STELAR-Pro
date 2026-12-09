#!/usr/bin/env python3
"""Compare optimized native paths with a frozen completion-corrected build."""
import argparse
import json
from pathlib import Path
import re
import subprocess

from check_s6_reference import fixture
from parity import cluster_set, score, topology

ROOT = Path(__file__).resolve().parents[2]


def run(binary, path, source, mode, threads, intersection, gpu, flags, tagged):
    path.mkdir(parents=True, exist_ok=True)
    command = [str(binary), "-i", str(source), "-o", str(path / "species.tree"),
               "--search-space", mode, "--threads", str(threads),
               "--intersection", intersection, "--gpu-strict" if gpu else "--cpu",
               "--s3-rounds", "2", "--s3-seed", "-17", "--verify-weights",
               "--dump-clusters", str(path / "clusters.tsv"), *flags]
    if tagged:
        command.append("--tagged-input")
    (path / "command.json").write_text(json.dumps(command, indent=2) + "\n")
    done = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, timeout=300)
    log = done.stdout + done.stderr
    (path / "terminal.log").write_text(log)
    assert done.returncode == 0, f"exit {done.returncode}: {log[-3000:]}"
    stats = json.loads((path / "species.tree.stats.json").read_text())
    assert stats["families"] == len(source.read_text().strip().splitlines())
    actual = {
        "topology": topology((path / "species.tree").read_text()),
        "newick": (path / "species.tree").read_text(),
        "clades": cluster_set(path / "clusters.tsv"),
        "score": score(log), "objective": score(log, "optimization"),
        "calls": re.findall(r"Weight calculation: (\d+) scored splits", log),
        "weights": (path / "species.tree.weights.tsv").read_text(),
        "partitions": stats["partitions"], "clusters": stats["clusters"],
        "scored": stats["scored_splits"],
    }
    return actual, log


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reference", type=Path, required=True)
    p.add_argument("--native", type=Path, required=True)
    p.add_argument("--gpu", type=Path)
    p.add_argument("--workers", type=int, nargs="+", default=[1, 4])
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    inputs = args.output / "inputs"
    inputs.mkdir(exist_ok=True)
    scope = ROOT / "cpp/test/fixtures/s4_scopes.trees"
    for n in (101, 129, 201):
        (inputs / f"n{n}.trees").write_text(fixture(n, families=7))
    cases = [("s1", scope, True, []), ("s2", scope, True, []),
             ("s2-exhaustive-cross", scope, True, ["--exhaustive", "--cross-tree-splits"]),
             ("s3-fallback", scope, True, [])]
    cases += [(f"s3-{n}", inputs / f"n{n}.trees", False, []) for n in (101, 129, 201)]
    cases += [("s2-raw", inputs / "n101.trees", False, []),
              ("s2-raw-exhaustive-cross", inputs / "n101.trees", False,
               ["--exhaustive", "--cross-tree-splits"])]
    cases += [("s3-129-cross", inputs / "n129.trees", False,
               ["--cross-tree-splits", "--gpu-dp-state-space-construction-output-cap", "12"])]
    rows = []
    for name, source, tagged, flags in cases:
        mode = name.split("-")[0]
        for intersection in ("I1", "I2"):
            folder = args.output / f"{name}-{intersection}"
            expected, _ = run(args.reference.resolve(), folder / "reference", source,
                              mode, 1, intersection, False, flags, tagged)
            engines = [(f"cpu-{workers}", args.native, workers, False) for workers in args.workers]
            if args.gpu:
                workers = max(args.workers)
                engines.append((f"gpu-{workers}", args.gpu, workers, True))
            for engine, binary, threads, gpu in engines:
                row = {"case": name, "intersection": intersection, "engine": engine}
                try:
                    actual, log = run(binary.resolve(), folder / engine, source, mode,
                                      threads, intersection, gpu, flags, tagged)
                    for key in expected:
                        assert expected[key] == actual[key], f"reference differs: {key}"
                    if mode == "s3" and not tagged:
                        assert log.count("Original observation preparation:") == 1
                        assert "shared by S3 guides and final DP" in log
                    row.update(status="PASS", calls=actual["calls"], score=str(actual["score"]))
                except (AssertionError, OSError, ValueError, subprocess.TimeoutExpired) as error:
                    row.update(status="FAIL", error=str(error))
                rows.append(row)
                (args.output / "results.json").write_text(json.dumps(rows, indent=2) + "\n")
                print(name, intersection, engine, row["status"], row.get("error", ""), flush=True)
    failures = sum(r["status"] != "PASS" for r in rows)
    print(len(rows), "comparisons;", failures, "failures", flush=True)
    return bool(failures)


if __name__ == "__main__":
    raise SystemExit(main())
