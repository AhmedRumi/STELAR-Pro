#!/usr/bin/env python3
"""Run C++ s3 I2 on the saved 2,000-taxon R1 benchmark input."""
from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

import benchmark_java_cpp as benchmark


def main() -> int:
    root = benchmark.ROOT
    old_work = root / "cpp/validation/paired-s2-s3-20261127"
    old_manifest = json.loads((old_work / "manifest.json").read_text())
    case = dict(next(c for c in old_manifest["cases"] if c["dataset"] == "taxa2000_R1"))
    assert benchmark.digest(Path(case["input"])) == case["input_sha256"]
    assert benchmark.digest(Path(case["truth"])) == case["truth_sha256"]

    output = root.parent / "data/taxa2000_gt1000_dup1_loss0.1_pop45800000/R1/stelar-pro/stelar-cpp-s3-I2-20261130"
    output.mkdir(parents=True, exist_ok=True)
    case["output"] = str(output)
    native = root / "cpp/bin/stelar-pro-cpp"
    manifest = {
        "baseline": str(old_work), "cases": [case], "threads": old_manifest["threads"],
        "cpp_binary_sha256": benchmark.digest(native),
        "native_backend_sha256": {},
    }
    benchmark.save(output / "manifest.json", manifest)
    args = SimpleNamespace(native=native, classes=None, work=output,
                           threads=old_manifest["threads"], xmx=None,
                           timeout=7200, sample_interval=.25, intersection="I2")
    row = benchmark.run_one(case, ("cpp-s3-I2", "cpp", "s3"), args, manifest)
    if row["exit_code"]:
        return row["exit_code"]

    i1_folder = Path(old_manifest["cases"][-1]["output"]) / "cpp-s3"
    i1 = json.loads((i1_folder / "row.json").read_text())
    checks = {
        "rooted_topology": benchmark.topology(benchmark.read_tree(Path(row["tree"]))) ==
                           benchmark.topology(benchmark.read_tree(Path(i1["tree"]))),
        "final_score": row["final_score"] == i1["final_score"],
        "all_weight_calls": row["weight_calls"] == i1["weight_calls"],
        "candidate_clusters": row["candidate_clusters"] == i1["candidate_clusters"],
        "rf": row["rf"]["raw_rf"] == i1["rf"]["raw_rf"],
    }
    benchmark.save(output / "parity.json", checks)

    lines = [
        "# C++ S3 I2 on 2,000-taxon R1", "",
        "One strict-GPU inference, 28 workers. Same species-mapped input as the saved I1 benchmark.",
        "Elapsed time includes preprocessing, rooting/tagging and inference. GPU RAM is a sampled process-attributed peak.", "",
        "| Method | RF / 3996 | Wall time (s) | Peak RSS (MiB) | GPU RAM (MiB) | Final scored splits |",
        "|---|---:|---:|---:|---:|---:|",
        f"| C++ S3 I2 | {row['rf']['raw_rf']} ({row['rf']['rf_rate']:.2%}) | {row['wall_seconds']:.2f} | {row['peak_rss_kib']/1024:.1f} | {row['gpu_peak_sampled_mib']} sampled | {row['final_scored_splits']} |",
        f"| C++ S3 I1, saved | {i1['rf']['raw_rf']} ({i1['rf']['rf_rate']:.2%}) | {i1['wall_seconds']:.2f} | {i1['peak_rss_kib']/1024:.1f} | {i1['gpu_peak_sampled_mib']} sampled | {i1['final_scored_splits']} |",
        "| Java S6, saved | 294 (7.36%) | 249.41 | 5312.5 | 182 monitored | 2031 |",
        "| C++ S2 I1, saved | 300 (7.51%) | 688.86 | 1371.9 | 486 sampled | 576617 |",
        "| Java S4, saved | 300 (7.51%) | 1717.41 | 6433.8 | 484 monitored | 576617 |",
        "",
        f"I1/I2 checks: {sum(checks.values())}/{len(checks)} match (rooted topology, score, every weight call, candidate count, RF).",
        "The saved runs were measured on earlier dates; wall times are not a same-day controlled comparison.",
        "", "See cpp-s3-I2/terminal.log, resource.txt, gpu_samples.csv, row.json and parity.json.",
    ]
    (output / "SUMMARY.md").write_text("\n".join(lines) + "\n")
    benchmark.save(output / "current.json", {"status": "complete", "parity": checks})
    return 0 if all(checks.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
