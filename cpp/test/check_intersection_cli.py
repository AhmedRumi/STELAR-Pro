#!/usr/bin/env python3
"""Exact I1/I2 CLI parity on all retained modes and index-sensitive inputs.

This is a small correctness suite, not a benchmark. Artifacts retain commands,
logs, candidate-clade dumps, output trees and exact intermediate weight counts.
Use --gpu to replay the same cases in strict CUDA mode as well as CPU.
"""
import argparse
import json
from pathlib import Path
import re
import subprocess

from check_s6_reference import fixture
from parity import cluster_set, score, topology

ROOT = Path(__file__).resolve().parents[2]


def execute(command, folder, name):
    (folder / f"{name}.command.json").write_text(json.dumps(list(map(str, command)), indent=2) + "\n")
    result = subprocess.run(list(map(str, command)), cwd=ROOT, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            timeout=180)
    (folder / f"{name}.log").write_text(result.stdout)
    if result.returncode:
        raise AssertionError(f"{name}: exit {result.returncode}: {result.stdout[-3000:]}")
    return result.stdout


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, required=True)
    parser.add_argument("--gpu", type=Path)
    parser.add_argument("--legacy", type=Path,
                        help="frozen pre-I2 executable; compare its original I1 without selector")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    inp = out / "inputs"
    inp.mkdir(exist_ok=True)
    text = {
        "binary": "((A,B),((C,D),(E,F)));\n((A,B),((C,D),(E,F)));\n((A,C),((B,D),(E,F)));\n",
        "incomplete": "((A,B),(C,D));\n((A,B),(E,F));\n((A,E),(C,(D,F)));\n((A,B),C);\n",
        "multicopy": (ROOT / "cpp/test/fixtures/s4_scopes.trees").read_text(),
        # Copies separated by more than one speciation root distinguish range
        # membership from occurrence multiplicity and species-set subtraction.
        "crossing-copies": "(((A,B),(A,C)),((D,E),(B,F)));\n(((A,B),(A,C)),((D,E),(B,F)));\n((A,D),((B,C),(E,F)));\n",
        "polytomy": "(A,(B,C,D,E,F));\n((A,B),(C,D,E,F));\n((A,C),((B,D),(E,F)));\n",
    }
    for n in (101, 129):
        text[f"n{n}"] = fixture(n, families=5)
    for name, contents in text.items():
        (inp / f"{name}.trees").write_text(contents)
    (inp / "taxa.txt").write_text("A\nF\nD\nC\nA\nAbsent\n")
    (inp / "species.tree").write_text("((A,B),((C,D),(E,F)));\n")
    cases = []
    for mode in ("s1", "s2", "s3"):
        for name in ("binary", "incomplete", "multicopy", "crossing-copies", "polytomy"):
            cases.append((f"{name}-{mode}", name, mode, []))
    for name, extra in (
        ("exhaustive", ["--exhaustive"]),
        ("cross", ["--cross-tree-splits"]),
        ("cross-exhaustive", ["--exhaustive", "--cross-tree-splits"]),
        ("cross-small-tile", ["--cross-tree-splits",
                              "--gpu-dp-state-space-construction-output-cap", "12"]),
        ("unpruned", ["--no-prune-search-space"]),
        ("many-seeds", ["--seeds", "4"]),
        ("taxa", ["--taxa-file", str(inp / "taxa.txt")]),
        ("int128", ["--large-n-score-type", "int128"]),
        ("double", ["--large-n-score-type", "double"]),
        ("batch", ["--gpu-batch-size", "3"]),
    ):
        cases.append((name, "multicopy" if name != "taxa" else "binary", "s2", extra))
    cases.append(("unresolved", "polytomy", "s1", ["--keep-polytomy-during-inference"]))
    for n in (101, 129):
        cases.append((f"active-s3-{n}", f"n{n}", "s3", []))
    cases.append(("active-s3-cross", "n101", "s3", ["--cross-tree-splits"]))
    cases.append(("fallback-s3-cross", "multicopy", "s3", ["--cross-tree-splits"]))
    modes = [("cpu", args.native.resolve(), "--cpu")]
    if args.gpu:
        modes.append(("gpu", args.gpu.resolve(), "--gpu-strict"))
    if args.legacy:
        modes.append(("legacy", args.legacy.resolve(), "--cpu"))
    rows = []
    failures = []
    for name, source, mode, extra in cases:
        folder = out / name
        folder.mkdir(exist_ok=True)
        oracle = None
        for device, binary, compute in modes:
            # An I1 CPU baseline fixes candidate insertion/tie order; both
            # intersections must match it, independent of thread scheduling.
            threads = (1, 4) if device == "cpu" else ((1,) if device == "legacy" else (4,))
            for thread in threads:
                for intersection in (("I1",) if device == "legacy" else ("I1", "I2")):
                    label = f"{device}-{thread}-{intersection}"
                    tree = folder / f"{label}.tree"
                    clusters = folder / f"{label}.clusters"
                    cmd = [binary, "-i", inp / f"{source}.trees", "-o", tree,
                           compute, "--threads", str(thread), "--search-space", mode,
                           *([] if device == "legacy" else ["--intersection", intersection]),
                           "--dump-clusters", clusters,
                           "--s6-rounds", "2", "--s6-seed", "7", *extra]
                    row = {"case": name, "engine": label}
                    try:
                        log = execute(cmd, folder, label)
                        if (device == "gpu" and intersection == "I2" and
                                "--cross-tree-splits" in extra):
                            assert "CUDA I2 indexed cross-tree construction:" in log, \
                                "strict I2 GPU mode did not execute indexed CUDA cross construction"
                            assert "I2 cross-tree candidates: CPU" not in log, \
                                "strict I2 GPU cross construction silently ran on CPU"
                            assert "CUDA cross-tree fallback:" not in log, \
                                "strict I2 GPU cross construction entered a fallback"
                        stats = json.loads(Path(str(tree) + ".stats.json").read_text())
                        if device != "legacy":
                            assert stats["intersection"] == intersection, "CLI selected wrong intersection backend"
                        actual = {"topology": topology(tree.read_text()),
                                  "clades": cluster_set(clusters),
                                  "score": score(log),
                                  "optimization": score(log, "Optimization"),
                                  "calls": list(map(int, re.findall(r"Weight calculation: (\d+) scored splits", log))),
                                  "scored": stats["scored_splits"]}
                        if (device == "gpu" and intersection == "I2" and
                                "--cross-tree-splits" in extra):
                            assert log.count("CUDA I2 indexed cross-tree construction:") == len(actual["calls"]), \
                                "not every backbone/final DP used indexed CUDA cross construction"
                        if oracle is None:
                            oracle = actual
                        for key in actual:
                            if actual[key] != oracle[key]:
                                raise AssertionError(f"I1 CPU baseline differs in {key}")
                        row.update(status="PASS", score=actual["score"], calls=actual["calls"])
                    except (AssertionError, ValueError, OSError) as error:
                        row.update(status="FAIL", error=str(error))
                        failures.append(row)
                    rows.append(row)
                    (out / "parity.json").write_text(json.dumps(rows, indent=2) + "\n")
                    print(f"{name} {label}: {row['status']}", flush=True)
    for source in ("binary", "crossing-copies", "polytomy"):
        folder = out / f"score-only-{source}"
        folder.mkdir(exist_ok=True)
        oracle = None
        for device, binary, compute in modes:
            for intersection in (("I1",) if device == "legacy" else ("I1", "I2")):
                label = f"{device}-{intersection}"
                cmd = [binary, "-i", inp / f"{source}.trees", compute,
                       *([] if device == "legacy" else ["--intersection", intersection]),
                       "--threads", "4",
                       "--score-species-tree", inp / "species.tree"]
                row = {"case": f"score-only-{source}", "engine": label}
                try:
                    actual = score(execute(cmd, folder, label))
                    if oracle is None:
                        oracle = actual
                    assert actual == oracle, "score-only I1/I2 objective differs"
                    row.update(status="PASS", score=actual)
                except (AssertionError, ValueError, OSError) as error:
                    row.update(status="FAIL", error=str(error))
                    failures.append(row)
                rows.append(row)
                (out / "parity.json").write_text(json.dumps(rows, indent=2) + "\n")
                print(f"score-only-{source} {label}: {row['status']}", flush=True)
    # Explicitly missing --intersection must be exactly the I2 default. Invalid
    # choices must fail instead of silently selecting a different backend.
    folder = out / "flag-default"
    folder.mkdir(exist_ok=True)
    base = [args.native.resolve(), "-i", inp / "binary.trees", "--cpu", "--search-space", "s2"]
    default = execute([*base, "-o", folder / "default.tree"], folder, "default")
    selected = execute([*base, "--intersection", "I2", "-o", folder / "selected.tree"], folder, "selected")
    assert "Intersection strategy: I2" in default, "native default did not select indexed I2"
    assert "Intersection strategy: I2" in selected, "explicit I2 did not select indexed backend"
    assert json.loads((folder / "default.tree.stats.json").read_text())["intersection"] == "I2"
    assert score(default) == score(selected)
    assert topology((folder / "default.tree").read_text()) == topology((folder / "selected.tree").read_text())
    choices = [
        ("lowercase-equals", [*base, "--intersection=i2"], "I2"),
        ("before-preset", [base[0], "--intersection", "I1", *base[1:]], "I1"),
        ("last-choice", [*base, "--intersection", "I1", "--intersection", "I2"], "I2"),
    ]
    for label, cmd, expected in choices:
        output = folder / f"{label}.tree"
        execute([*cmd, "-o", output], folder, label)
        assert json.loads(Path(str(output) + ".stats.json").read_text())["intersection"] == expected
    invalid = subprocess.run(list(map(str, [*base, "--intersection", "I3"])), cwd=ROOT,
                             text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=30)
    (folder / "invalid.log").write_text(invalid.stdout)
    assert invalid.returncode, "unsupported --intersection value was accepted"
    print(f"{len(rows)} inference comparisons; {len(failures)} failures; default/rejection PASS")
    return bool(failures)


if __name__ == "__main__":
    raise SystemExit(main())
