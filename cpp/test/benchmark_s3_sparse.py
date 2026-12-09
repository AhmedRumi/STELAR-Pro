#!/usr/bin/env python3
"""Sequential before/after GPU tests of sparse S3 placements, including R2."""
import argparse
import csv
import fcntl
import json
from pathlib import Path
import statistics

import benchmark_java_cpp as bench
import benchmark_s3_placement as placement

TAG = "stelar-cpp-s3-sparse-placement-20261209"


def report(cases, args):
    rows, checks = [], []
    for case in cases:
        pair = {}
        for stage in ("before", "after"):
            source = Path(case["output"]) / f"gpu-{stage}/row.json"
            if source.exists():
                row = json.loads(source.read_text())
                rows.append(row)
                if row["exit_code"] == 0:
                    pair[stage] = row
        if len(pair) == 2:
            checks.append(placement.compare(pair["before"], pair["after"]))
    bench.save(args.output_dir / "results.json", rows)
    bench.save(args.output_dir / "parity.json", checks)
    fields = ["dataset", "replicate", "stage", "wall_seconds", "placement_seconds",
              "peak_rss_mib", "gpu_peak_sampled_mib", "rf_rate", "final_score",
              "weight_calls", "exit_code", "log"]
    with (args.output_dir / "results.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fields)
        writer.writeheader()
        for row in rows:
            values = {key: row.get(key) for key in fields}
            values["peak_rss_mib"] = row.get("peak_rss_kib", 0) / 1024
            values["rf_rate"] = row.get("rf", {}).get("rf_rate")
            writer.writerow(values)
    lines = ["# S3 sparse placement: controlled GPU comparison", "",
             "One inference at a time, I2, 28 CPU workers, strict CUDA. Wall time includes "
             "normal preprocessing/rooting/tagging. Placement time includes sparse-plan "
             "construction and uploads in all four rounds. RAM is GNU-time peak RSS; "
             "VRAM is sampled process-attributed GPU memory. Compilation and parity checks "
             "are outside timings.", "",
             "| Dataset | Version | Runs | RF | Wall s | Placement s | RAM MiB | VRAM MiB |",
             "|---|---|---:|---:|---:|---:|---:|---:|"]
    for dataset in dict.fromkeys(case["dataset"] for case in cases):
        for stage in ("before", "after"):
            group = [row for row in rows if row["dataset"] == dataset and
                     row["stage"] == stage and row["exit_code"] == 0]
            if not group:
                continue
            mean = lambda key: statistics.fmean(row[key] for row in group)
            gpu = [row["gpu_peak_sampled_mib"] for row in group
                   if row.get("gpu_peak_sampled_mib") is not None]
            gpu_text = f"{statistics.fmean(gpu):.1f}" if gpu else "unavailable"
            lines.append(f"| {dataset} | {stage} | {len(group)} | "
                f"{statistics.fmean(row['rf']['rf_rate'] for row in group):.4%} | "
                f"{mean('wall_seconds'):.2f} | {mean('placement_seconds'):.4f} | "
                f"{mean('peak_rss_kib') / 1024:.1f} | {gpu_text} |")
    mismatches = [check for check in checks if not all(check[key] for key in placement.CHECKS)]
    lines += ["", f"Exact parity: {len(checks) - len(mismatches)}/{len(checks)} completed pairs "
              "match rooted topology, final score, every weight-call split count, candidate "
              "cluster count and RF.", "", "See results.csv for per-replicate timings and logs."]
    (args.output_dir / "SUMMARY.md").write_text("\n".join(lines) + "\n")
    return bool(mismatches)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before", type=Path, required=True)
    parser.add_argument("--after", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--replicates", type=int, default=10)
    parser.add_argument("--large", action="store_true")
    parser.add_argument("--threads", type=int, default=28)
    parser.add_argument("--timeout", type=float, default=7200)
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()
    args.output_dir = args.output_dir.resolve()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.runs_dir, args.compute, args.intersection = None, "gpu", "I2"
    cases = [case for case in bench.datasets(TAG) if
             (case["dataset"] == "sim200_dup1_loss1" and int(case["replicate"]) <= args.replicates)
             or (args.large and case["dataset"] == "taxa2000_R1")]
    if args.large:
        r2 = bench.ROOT.parent / "data/taxa2000_gt1000_dup1_loss0.1_pop45800000/R2"
        cases.append(dict(dataset="taxa2000_R2", replicate="R2",
            input=str(r2 / "stelar-pro/all_gt_stripped.trees"),
            truth=str(r2 / "species-tree/s_tree.trees"), output=str(r2 / "stelar-pro" / TAG)))
        cases[-1]["input_sha256"] = bench.digest(Path(cases[-1]["input"]))
        cases[-1]["truth_sha256"] = bench.digest(Path(cases[-1]["truth"]))
    with (args.output_dir / ".benchmark.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if not args.report_only:
            bench.save(args.output_dir / "manifest.json", dict(cases=cases,
                before=str(args.before), after=str(args.after), threads=args.threads))
            for case in cases:
                for args.stage, native in (("before", args.before), ("after", args.after)):
                    digest = bench.digest(native)
                    folder = Path(case["output"]) / f"gpu-{args.stage}"
                    old = folder / "row.json"
                    if args.stage == "after" and old.exists():
                        saved = json.loads(old.read_text())
                        previous = saved.get("signature", {}).get("engine_sha256", "")
                        if previous and previous != digest:
                            folder.rename(folder.with_name("gpu-initial-" + previous[:12]))
                    row = placement.run_one(case, args, native.resolve(), digest)
                    mismatch = report(cases, args)
                    if row["exit_code"] or mismatch:
                        return row["exit_code"] or 1
        return int(report(cases, args))


if __name__ == "__main__":
    raise SystemExit(main())
