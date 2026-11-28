#!/usr/bin/env python3
"""Run only temporary duplication-scope S2; compare with the saved strict run."""
from __future__ import annotations

import csv
import json
from pathlib import Path
from types import SimpleNamespace
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "cpp/test"))
import benchmark_java_cpp as benchmark


def main():
    base = ROOT.parent / "data/taxa2000_gt1000_dup1_loss0.1_pop45800000/R1"
    baseline_file = base / "stelar-pro/stelar-cpp-java-s2-s3-20261127/cpp-s2/row.json"
    baseline = json.loads(baseline_file.read_text())
    work = base / "stelar-pro/cpp-s2-duplication-scope-20261128"
    work.mkdir(parents=True, exist_ok=True)
    native = HERE / "bin/stelar-pro-cpp-s2-duplication"
    source = base / "stelar-pro/all_gt_stripped.trees"
    truth = base / "species-tree/s_tree.trees"
    assert benchmark.digest(source) == baseline["signature"]["input_sha256"]
    assert benchmark.digest(truth) == baseline["signature"]["truth_sha256"]
    assert benchmark.digest(ROOT / "cpp/bin/stelar-pro-cpp") == baseline["signature"]["engine_sha256"]
    manifest = dict(cpp_binary_sha256=benchmark.digest(native), native_backend_sha256={},
                    baseline=str(baseline_file), threads=28, scope="DUPLICATION",
                    production_main_sha256=benchmark.digest(ROOT / "cpp/src/main.cpp"),
                    shared_objects={p.name: benchmark.digest(p) for p in
                                    (ROOT / "cpp/build").glob("*.o")
                                    if p.name in ("core.o", "s4.o", "s6.o", "cuda.o")})
    benchmark.save(work / "manifest.json", manifest)
    case = dict(dataset="taxa2000_R1", replicate="R1", input=str(source), truth=str(truth),
                input_sha256=benchmark.digest(source), truth_sha256=benchmark.digest(truth),
                output=str(work))
    args = SimpleNamespace(native=native, threads=28, work=work, timeout=14400,
                           sample_interval=.25)
    row = benchmark.run_one(case, ("cpp-s2-duplication", "cpp", "s2"), args, manifest)
    if row["exit_code"]:
        return row["exit_code"]
    entries = [("C++ s2 strict (saved 2026-11-27)", baseline),
               ("C++ s2 duplication scope (temporary)", row)]
    fields = ["method", "rf_rate", "raw_rf", "wall_seconds", "peak_rss_mib",
              "gpu_peak_sampled_mib", "candidate_clusters", "final_scored_splits",
              "weight_seconds", "final_score"]
    with (work / "results.csv").open("w") as out:
        writer = csv.DictWriter(out, fieldnames=fields)
        writer.writeheader()
        for name, item in entries:
            writer.writerow(dict(method=name, rf_rate=item["rf"]["rf_rate"],
                                 raw_rf=item["rf"]["raw_rf"], wall_seconds=item["wall_seconds"],
                                 peak_rss_mib=item["peak_rss_kib"] / 1024,
                                 gpu_peak_sampled_mib=item["gpu_peak_sampled_mib"],
                                 candidate_clusters=item["candidate_clusters"],
                                 final_scored_splits=item["final_scored_splits"],
                                 weight_seconds=sum(item["weight_seconds"]),
                                 final_score=item["final_score"]))
    benchmark.save(work / "results.json", [baseline, row])
    benchmark.save(work / "current.json", dict(status="complete", log=row["log"],
                                               results=str(work / "results.csv")))
    print("COMPARISON", str(work / "results.csv"), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
