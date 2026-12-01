#!/usr/bin/env python3
"""Sequential S3 I2 checks against an unoptimized, completion-corrected build.

Run each implementation separately with --stage. Timing excludes comparison
and compilation; original input/preprocessing and native inference are included.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import statistics
from types import SimpleNamespace

import benchmark_java_cpp as bench


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", choices=("reference", "optimized"), required=True)
    p.add_argument("--large", action="store_true")
    p.add_argument("--replicates", type=int, default=10)
    p.add_argument("--work", type=Path, required=True)
    args = p.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    native = (bench.ROOT / "cpp/validation/s3-optimizations-20261201/before/bin/stelar-corrected-gpu"
              if args.stage == "reference" else bench.ROOT / "cpp/bin/stelar-pro-cpp")
    runtime = SimpleNamespace(native=native, classes=None, work=work, threads=28,
                              xmx=None, timeout=7200, sample_interval=.25, intersection="I2")
    manifest = {"cpp_binary_sha256": bench.digest(native), "native_backend_sha256": {}}
    bench.save(work / f"manifest-{args.stage}.json", dict(native=str(native), **manifest))
    cases = bench.datasets("stelar-cpp-s3-optimized-20261201")
    selected = [c for c in cases if
                (c["dataset"] == "sim200_dup1_loss1" and int(c["replicate"]) <= args.replicates) or
                (args.large and c["dataset"] == "taxa2000_R1")]
    for case in selected:
        row = bench.run_one(case, (f"cpp-s3-{args.stage}", "cpp", "s3"), runtime, manifest)
        if row["exit_code"]:
            return row["exit_code"]
    rows, parity = [], []
    for case in selected:
        paired = {}
        for stage in ("reference", "optimized"):
            path = Path(case["output"]) / f"cpp-s3-{stage}/row.json"
            if path.exists():
                row = json.loads(path.read_text())
                rows.append(row)
                paired[stage] = row
        if len(paired) == 2:
            old, new = paired["reference"], paired["optimized"]
            checks = dict(
                rooted_topology=bench.topology(bench.read_tree(Path(old["tree"]))) ==
                                bench.topology(bench.read_tree(Path(new["tree"]))),
                exact_score=old["final_score"] == new["final_score"],
                all_weight_calls=old["weight_calls"] == new["weight_calls"],
                candidates=old["candidate_clusters"] == new["candidate_clusters"],
                rf=old["rf"] == new["rf"])
            parity.append(dict(dataset=case["dataset"], replicate=case["replicate"], **checks))
    bench.save(work / "results.json", rows)
    bench.save(work / "parity.json", parity)
    fields = ["dataset", "replicate", "method", "rf_rate", "wall_seconds", "peak_rss_mib",
              "gpu_peak_sampled_mib", "final_scored_splits", "weight_seconds_total", "final_score"]
    with (work / "results.csv").open("w") as f:
        writer = csv.DictWriter(f, fields)
        writer.writeheader()
        for row in rows:
            r = {k: row.get(k) for k in fields}
            r.update(rf_rate=row["rf"]["rf_rate"], peak_rss_mib=row["peak_rss_kib"] / 1024,
                     weight_seconds_total=sum(row["weight_seconds"]))
            writer.writerow(r)
    lines = ["# S3 optimizations versus the completion-corrected reference", "",
             "Strict CUDA, I2, 28 CPU workers, one inference at a time. The reference changes only completion-node admission; it contains none of the subsequent optimizations.", "",
             "| Dataset | Build | n | RF | Wall s | Peak RSS MiB | Sampled GPU MiB | Final splits |",
             "|---|---|---:|---:|---:|---:|---:|---:|"]
    for dataset in dict.fromkeys(r["dataset"] for r in rows):
        for stage in ("reference", "optimized"):
            group = [r for r in rows if r["dataset"] == dataset and r["method"].endswith(stage)]
            if not group:
                continue
            mean = lambda fn: statistics.fmean(fn(r) for r in group)
            lines.append(f"| {dataset} | {stage} | {len(group)} | {mean(lambda r:r['rf']['rf_rate']):.4%} | {mean(lambda r:r['wall_seconds']):.2f} | {mean(lambda r:r['peak_rss_kib']/1024):.1f} | {mean(lambda r:r['gpu_peak_sampled_mib']):.1f} | {mean(lambda r:r['final_scored_splits']):.1f} |")
    mismatch = [r for r in parity if not all(r[k] for k in
                ("rooted_topology", "exact_score", "all_weight_calls", "candidates", "rf"))]
    lines += ["", f"Paired exact checks: {len(parity)-len(mismatch)}/{len(parity)} pass.",
              "GPU figures are process-attributed samples, not exact device allocation maxima."]
    (work / "SUMMARY.md").write_text("\n".join(lines) + "\n")
    bench.save(work / "current.json", dict(status="failed" if mismatch else "complete",
                                          stage=args.stage, cases=len(selected),
                                          paired=len(parity), mismatches=len(mismatch)))
    print("PAIRED", len(parity), "MISMATCHES", len(mismatch), flush=True)
    return bool(mismatch)


if __name__ == "__main__":
    raise SystemExit(main())
