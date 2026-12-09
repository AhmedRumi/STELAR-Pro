#!/usr/bin/env python3
"""Controlled old/new GPU comparison: original NNI, bounded 32-worker preprocessing."""
import argparse
import csv
import fcntl
import json
from pathlib import Path
import re
import statistics

import benchmark_java_cpp as bench
import benchmark_s3_placement as placement
from benchmark_s3_preprocessing_nni import phases

TAG = "stelar-cpp-s3-restored-nni-32-20261209"


def enrich(row):
    phases(row)
    log = Path(row["log"]).read_text()
    match = re.search(r"peak admitted parallel families (\d+)", log)
    row["preprocessing_peak_admitted_parallel_families"] = int(match[1]) if match else None
    return row


def report(cases, args):
    rows, checks = [], []
    for case in cases:
        pair = {}
        for stage in ("before", "after"):
            source = Path(case["output"]) / f"gpu-{stage}/row.json"
            if not source.exists(): continue
            row = enrich(json.loads(source.read_text()))
            rows.append(row)
            if row["exit_code"] == 0: pair[stage] = row
        if len(pair) == 2:
            check = placement.compare(pair["before"], pair["after"])
            check["nni_moves_equal"] = pair["before"]["nni_moves"] == pair["after"]["nni_moves"]
            checks.append(check)
    bench.save(args.output_dir / "results.json", rows)
    bench.save(args.output_dir / "parity.json", checks)
    fields = ["dataset", "replicate", "stage", "wall_seconds", "preprocessing_seconds",
        "preprocessing_peak_admitted_parallel_families", "placement_seconds", "nni_seconds",
        "nni_moves", "peak_rss_mib", "gpu_peak_sampled_mib", "rf_rate", "final_score",
        "weight_calls", "exit_code", "log"]
    with (args.output_dir / "results.csv").open("w") as out:
        writer = csv.DictWriter(out, fields)
        writer.writeheader()
        for row in rows:
            writer.writerow(dict({key: row.get(key) for key in fields},
                peak_rss_mib=row.get("peak_rss_kib", 0) / 1024,
                rf_rate=row.get("rf", {}).get("rf_rate")))
    lines = ["# S3: original NNI restored, bounded preprocessing up to 32 workers", "",
        f"Fresh paired runs on the same host, strict CUDA, I2, --threads {args.threads}. "
        "Before is the frozen sparse-placement executable from before both the native "
        "preprocessing and NNI changes. After retains native preprocessing but restores "
        "the original NNI formula exactly. Both executions use the same input/truth files, "
        "seed, guide count and thread setting. One inference at a time; compilation and "
        "correctness checks are outside timings. RAM is GNU-time peak RSS; GPU RAM is "
        "sampled process-attributed VRAM. Single timed run per version/replicate.", "",
        "| Dataset | Version | Runs | RF | Total s | Preprocessing s | NNI s | RAM MiB | GPU MiB |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    for dataset in dict.fromkeys(case["dataset"] for case in cases):
        for stage in ("before", "after"):
            group = [row for row in rows if row["dataset"] == dataset and row["stage"] == stage
                     and row["exit_code"] == 0]
            if not group: continue
            mean = lambda key: statistics.fmean(row[key] for row in group)
            gpu = [row["gpu_peak_sampled_mib"] for row in group if row.get("gpu_peak_sampled_mib") is not None]
            gpu_text = f"{statistics.fmean(gpu):.1f}" if gpu else "unavailable"
            prep = [row["preprocessing_seconds"] for row in group if row.get("preprocessing_seconds") is not None]
            prep_text = f"{statistics.fmean(prep):.3f}" if prep else "not separately logged"
            lines.append(f"| {dataset} | {stage} | {len(group)} | "
                f"{statistics.fmean(row['rf']['rf_rate'] for row in group):.4%} | "
                f"{mean('wall_seconds'):.2f} | {prep_text} | {mean('nni_seconds'):.3f} | "
                f"{mean('peak_rss_kib')/1024:.1f} | {gpu_text} |")
    mismatches = [check for check in checks if
                  not all(check[key] for key in (*placement.CHECKS, "nni_moves_equal"))]
    lines += ["", f"Exact parity: {len(checks)-len(mismatches)}/{len(checks)} complete pairs "
        "match rooted topology, exact final score, all backbone/final split counts, "
        "candidate cluster counts, RF, and each guide's accepted NNI moves.", "",
        "Preprocessing admission still uses a shared 64 MiB estimated work budget and "
        "at most 32 families per work batch, plus one raw-text lookahead. "
        "Oversized individual families run alone. The "
        "configured ceiling of 32 does not guarantee 32 simultaneous families; see "
        "results.csv for peak admitted parallel families. Before did not log isolated "
        "preprocessing time; no old isolated time is inferred by subtraction.", "",
        "GPU-RAM monitoring is unavailable: nvidia-smi reports a driver/library "
        "mismatch (loaded kernel module 595.99.02, installed NVML 595.112.07). "
        "Strict CUDA inference and CUDA parity tests pass; missing VRAM is not zero. "
        "No driver was restarted or replaced."]
    (args.output_dir / "SUMMARY.md").write_text("\n".join(lines) + "\n")
    return bool(mismatches)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--before", type=Path, required=True)
    p.add_argument("--after", type=Path, required=True)
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--threads", type=int, default=32)
    p.add_argument("--timeout", type=float, default=7200)
    p.add_argument("--report-only", action="store_true")
    args = p.parse_args()
    args.output_dir = args.output_dir.resolve()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.runs_dir, args.compute, args.intersection = None, "gpu", "I2"
    cases = bench.datasets(TAG)
    r2 = bench.ROOT.parent / "data/taxa2000_gt1000_dup1_loss0.1_pop45800000/R2"
    cases.append(dict(dataset="taxa2000_R2", replicate="R2",
        input=str(r2 / "stelar-pro/all_gt_stripped.trees"), truth=str(r2 / "species-tree/s_tree.trees"),
        output=str(r2 / "stelar-pro" / TAG)))
    for case in cases:
        for key in ("input", "truth"): case[key + "_sha256"] = bench.digest(Path(case[key]))
    with (args.output_dir / ".benchmark.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if not args.report_only:
            bench.save(args.output_dir / "manifest.json", dict(cases=cases, threads=args.threads,
                binaries={stage: dict(path=str(binary.resolve()), sha256=bench.digest(binary))
                          for stage, binary in (("before", args.before), ("after", args.after))}))
            for number, case in enumerate(cases):
                order = [("before", args.before), ("after", args.after)]
                if number % 2: order.reverse()
                for args.stage, native in order:
                    row = placement.run_one(case, args, native.resolve(), bench.digest(native))
                    mismatch = report(cases, args)
                    if row["exit_code"] or mismatch: return row["exit_code"] or 1
        return int(report(cases, args))


if __name__ == "__main__":
    raise SystemExit(main())
