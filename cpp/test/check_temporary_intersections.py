#!/usr/bin/env python3
"""Check I1/I2 and the I2 default in the current temporary C++ executables.

Run after building all four temporary variants. CPU checks always run; --gpu
also exercises strict CUDA. Retains commands, logs, clades and exact scores.
This is a focused correctness check, not a performance benchmark.
"""
import argparse
import json
from pathlib import Path
import re
import subprocess

from check_s6_reference import fixture
from parity import cluster_set, score, topology

ROOT = Path(__file__).resolve().parents[2]
TEMP = ROOT / "cpp/temporary-builds"
VARIANTS = {
    "s2-duplication": ("s2-duplication-scope", "stelar-pro-cpp-s2-duplication", "s2"),
    "s2-guide-bounded": ("s2-guide-topdown", "stelar-pro-cpp-s2-guide-bounded", "s2"),
    "s2-top-down": ("s2-guide-topdown", "stelar-pro-cpp-s2-top-down", "s2"),
    "s3-partition-dp": ("s3-partition-dp", "stelar-pro-cpp-s3-partition-dp", "s3"),
}
CROSS_MARKER = "CUDA I2 indexed cross-tree construction:"


def run(command, folder, require_success=True):
    folder.mkdir(parents=True, exist_ok=True)
    command = list(map(str, command))
    (folder / "command.json").write_text(json.dumps(command, indent=2) + "\n")
    result = subprocess.run(command, cwd=ROOT, text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, timeout=240)
    (folder / "terminal.log").write_text(result.stdout)
    if require_success and result.returncode:
        raise AssertionError(f"exit {result.returncode}: {result.stdout[-3000:]}")
    return result


def evidence(folder):
    tree = folder / "species.tree"
    stats = json.loads(Path(str(tree) + ".stats.json").read_text())
    log = (folder / "terminal.log").read_text()
    return {
        "topology": topology(tree.read_text()),
        "clades": cluster_set(folder / "clusters.tsv"),
        "score": score(log),
        "objective": score(log, "Optimization"),
        "weight_calls": list(map(int, re.findall(r"Weight calculation: (\d+) scored splits", log))),
        "final_scored": stats["scored_splits"],
    }, stats, log


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gpu", action="store_true", help="also run strict CUDA checks")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    output = args.output.resolve()
    inputs = output / "inputs"
    inputs.mkdir(parents=True, exist_ok=True)
    (inputs / "multicopy.trees").write_text(
        (ROOT / "cpp/test/fixtures/s4_scopes.trees").read_text())
    (inputs / "n129.trees").write_text(fixture(129, families=5))
    devices = [("cpu", "--cpu")] + ([("gpu", "--gpu-strict")] if args.gpu else [])
    for variant, (directory, stem, _) in VARIANTS.items():
        for device, _ in devices:
            binary = TEMP / directory / "bin" / (stem + ("-cpu" if device == "cpu" else ""))
            if not binary.is_file():
                parser.error(f"missing {variant} {device} executable: {binary}")
    cases = []
    for variant in VARIANTS:
        if variant.startswith("s2-"):
            cases.extend((variant, case, "multicopy", flags) for case, flags in (
                ("local", []), ("cross", ["--cross-tree-splits"]),
                ("exhaustive", ["--exhaustive"])))
        else:
            cases.extend((variant, case, source, flags) for case, source, flags in (
                ("fallback", "multicopy", []), ("active", "n129", []),
                ("active-cross", "n129", ["--cross-tree-splits"])))
    results, failures = [], []
    for variant, case, source, flags in cases:
        directory, stem, mode = VARIANTS[variant]
        oracle = None
        for device, compute in devices:
            binary = TEMP / directory / "bin" / (stem + ("-cpu" if device == "cpu" else ""))
            # Default-selection parity is checked in every case, including all
            # active partition DPs, not merely by inspecting --help output.
            for choice in ("I1", "I2", "default"):
                label = f"{variant}-{case}-{device}-{choice}"
                folder = output / label
                command = [binary, "-i", inputs / f"{source}.trees",
                           "-o", folder / "species.tree", compute, "--threads", "2",
                           "--search-space", mode, "--dump-clusters", folder / "clusters.tsv",
                           "--s6-rounds", "2", "--s6-seed", "7",
                           "--gpu-dp-state-space-construction-output-cap", "12", *flags]
                if choice != "default":
                    command.extend(["--intersection", choice])
                row = {"case": f"{variant}-{case}", "device": device, "intersection": choice}
                try:
                    run(command, folder)
                    actual, stats, log = evidence(folder)
                    expected = "I2" if choice == "default" else choice
                    assert stats["intersection"] == expected, "wrong intersection in output statistics"
                    assert f"Intersection strategy: {expected}" in log, "wrong selected strategy in log"
                    assert actual["weight_calls"], "inference skipped weight calculation"
                    if case.startswith("active"):
                        assert "S3 partition triplet DP:" in log, "fixture did not enter partition DP"
                        assert len(actual["weight_calls"]) > 3, "fixture did not score partition DPs"
                    if oracle is None:
                        oracle = actual
                    for key, value in actual.items():
                        assert value == oracle[key], f"I1 CPU baseline differs in {key}"
                    if device == "gpu":
                        assert "CPU fallback" not in log and "CUDA cross-tree fallback:" not in log, \
                            "strict GPU inference used a CPU fallback"
                    if device == "gpu" and expected == "I2" and "--cross-tree-splits" in flags:
                        assert log.count(CROSS_MARKER) == len(actual["weight_calls"]), \
                            "not every backbone/partition/final DP used indexed CUDA cross construction"
                        assert "I2 cross-tree candidates: CPU" not in log, "cross constructor ran on CPU"
                    row.update(status="PASS", score=actual["score"],
                               weight_calls=actual["weight_calls"], final_scored=actual["final_scored"])
                except (AssertionError, OSError, ValueError, subprocess.TimeoutExpired) as error:
                    row.update(status="FAIL", error=str(error))
                    failures.append(row)
                results.append(row)
                (output / "parity.json").write_text(json.dumps(results, indent=2) + "\n")
                print(f"{label}: {row['status']}", flush=True)
    # Check each standard executable, rather than assuming the wrappers share
    # the same parser or that a stale generated main has the current default.
    for variant, (directory, stem, mode) in VARIANTS.items():
        for device, compute in devices:
            binary = TEMP / directory / "bin" / (stem + ("-cpu" if device == "cpu" else ""))
            folder = output / f"{variant}-{device}-invalid"
            completed = run([binary, "-i", inputs / "multicopy.trees", compute,
                             "--search-space", mode, "--intersection", "I3"], folder, False)
            passed = completed.returncode != 0 and "intersection" in completed.stdout.lower()
            row = {"case": f"{variant}-invalid", "device": device,
                   "status": "PASS" if passed else "FAIL"}
            if not passed:
                row["error"] = "unsupported intersection was not clearly rejected"
                failures.append(row)
            results.append(row)
            print(f"{variant}-{device}-invalid: {row['status']}", flush=True)
    (output / "parity.json").write_text(json.dumps(results, indent=2) + "\n")
    summary = {"checks": len(results), "failures": len(failures), "gpu_executed": args.gpu}
    (output / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"{len(results)} checks; {len(failures)} failures", flush=True)
    return bool(failures)


if __name__ == "__main__":
    raise SystemExit(main())
