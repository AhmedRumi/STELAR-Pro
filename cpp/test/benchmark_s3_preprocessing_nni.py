#!/usr/bin/env python3
"""Compare bounded preprocessing / shorter NNI with saved current-S3 GPU runs."""
import argparse
import csv
import fcntl
import json
from pathlib import Path
import re
import statistics

import benchmark_java_cpp as bench
import benchmark_s3_placement as placement

TAG = "stelar-cpp-s3-preprocessing-nni-20261209"
BASELINE = bench.ROOT / "cpp/validation/s3-sparse-placement-20261209/benchmark/results.json"


def phases(row):
    log = Path(row["log"]).read_text()
    row["nni_round_seconds"] = list(map(float, re.findall(
        r"S3 triplet NNI refinement: ([0-9.eE+-]+) s", log)))
    row["nni_seconds"] = sum(row["nni_round_seconds"])
    row["nni_moves"] = list(map(int, re.findall(r"S3 triplet NNI: (\d+) improving moves", log)))
    row["preprocessing_seconds"] = next(iter(map(float, re.findall(
        r"Gene preprocessing \(resolution \+ rooting/tagging\): ([0-9.eE+-]+) s", log))), None)
    return row


def report(rows, path):
    bench.save(path / "results.json", rows)
    checks = []
    for before in rows:
        if before["stage"] != "before": continue
        after = next((row for row in rows if row["dataset"] == before["dataset"] and
                      row["replicate"] == before["replicate"] and row["stage"] == "after"), None)
        if after and after["exit_code"] == 0:
            checks.append(dict(dataset=before["dataset"], replicate=before["replicate"],
                backbone_weight_calls_equal=before["weight_calls"][:4] == after["weight_calls"][:4],
                before_final_splits=before["weight_calls"][-1],
                after_final_splits=after["weight_calls"][-1]))
    bench.save(path / "backbone-checks.json", checks)
    assert all(check["backbone_weight_calls_equal"] for check in checks)
    fields = ["dataset", "replicate", "stage", "wall_seconds", "preprocessing_seconds",
              "placement_seconds", "nni_seconds", "nni_moves", "peak_rss_mib",
              "gpu_peak_sampled_mib", "rf_rate", "final_score", "weight_calls", "exit_code", "log"]
    with (path / "results.csv").open("w") as out:
        writer = csv.DictWriter(out, fields)
        writer.writeheader()
        for row in rows:
            writer.writerow(dict({key: row.get(key) for key in fields},
                peak_rss_mib=row.get("peak_rss_kib", 0) / 1024,
                rf_rate=row.get("rf", {}).get("rf_rate")))
    lines = ["# S3 bounded preprocessing and reduced NNI", "",
        "Before: completed current sparse-placement GPU runs, same input/truth hashes, I2, "
        "28 CPU threads and strict CUDA. After: new runs, one inference at a time. "
        "Baseline measurements are reused, not rerun. Wall time includes all preprocessing. "
        "RAM is GNU-time peak RSS; GPU RAM is sampled process-attributed VRAM. "
        "The intended NNI budget change can change topology, RF, score and final splits. "
        "Preprocessing has separate exact byte/topology parity checks.", "",
        "| Dataset | Version | Runs | RF | Total s | NNI s | Mean NNI moves/guide | RAM MiB | GPU MiB |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    for dataset in dict.fromkeys(row["dataset"] for row in rows):
        for stage in ("before", "after"):
            group = [row for row in rows if row["dataset"] == dataset and row["stage"] == stage
                     and row["exit_code"] == 0]
            if not group: continue
            mean = lambda key: statistics.fmean(row[key] for row in group)
            moves = [move for row in group for move in row["nni_moves"]]
            gpu = [row["gpu_peak_sampled_mib"] for row in group if row.get("gpu_peak_sampled_mib") is not None]
            lines.append(f"| {dataset} | {stage} | {len(group)} | "
                f"{statistics.fmean(row['rf']['rf_rate'] for row in group):.4%} | "
                f"{mean('wall_seconds'):.2f} | {mean('nni_seconds'):.3f} | "
                f"{statistics.fmean(moves):.1f} | {mean('peak_rss_kib')/1024:.1f} | "
                f"{statistics.fmean(gpu):.1f} |")
    lines += ["", "See results.csv for all replicate results, accepted NNI moves, weight-call "
              "counts, exact scores and logs. New preprocessing is capped at 8 workers and "
              "a 64 MiB estimated family-work admission budget (one oversized family alone)."]
    (path / "SUMMARY.md").write_text("\n".join(lines) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--native", type=Path, required=True)
    p.add_argument("--output-dir", type=Path, required=True)
    p.add_argument("--threads", type=int, default=28)
    p.add_argument("--timeout", type=float, default=7200)
    p.add_argument("--report-only", action="store_true")
    args = p.parse_args()
    args.output_dir = args.output_dir.resolve()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    args.runs_dir, args.compute, args.intersection, args.stage = None, "gpu", "I2", "after"
    cases = bench.datasets(TAG)
    r2 = bench.ROOT.parent / "data/taxa2000_gt1000_dup1_loss0.1_pop45800000/R2"
    cases.append(dict(dataset="taxa2000_R2", replicate="R2",
        input=str(r2 / "stelar-pro/all_gt_stripped.trees"), truth=str(r2 / "species-tree/s_tree.trees"),
        output=str(r2 / "stelar-pro" / TAG)))
    for case in cases:
        for key in ("input", "truth"): case[key + "_sha256"] = bench.digest(Path(case[key]))
    baseline = [dict(row, stage="before", method="current-s3", reused=True)
                for row in json.loads(BASELINE.read_text()) if row["stage"] == "after"]
    previous_digest = bench.digest(bench.ROOT /
        "cpp/validation/s3-preprocessing-nni-20261209/bin/before-gpu")
    assert all(row["signature"]["engine_sha256"] == previous_digest for row in baseline)
    rows = []
    with (args.output_dir / ".benchmark.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        native = args.native.resolve()
        digest = bench.digest(native)
        for case in cases:
            before = next(row for row in baseline if row["dataset"] == case["dataset"] and
                          row["replicate"] == case["replicate"])
            assert before["exit_code"] == 0
            assert before["signature"]["command"][-3:] == ["--threads", str(args.threads), "--gpu-strict"]
            for key in ("input_sha256", "truth_sha256"):
                assert before["signature"][key] == case[key]
            rows.append(phases(before))
            if args.report_only:
                source = Path(case["output"]) / "gpu-after/row.json"
                if not source.exists(): continue
                row = json.loads(source.read_text())
            else:
                row = placement.run_one(case, args, native, digest)
            rows.append(phases(row))
            report(rows, args.output_dir)
            if row["exit_code"]: return row["exit_code"]
            assert len(row["nni_moves"]) == 4
            limit = 20 + int(row["rf"]["taxa"] ** .5)
            assert all(moves <= limit for moves in row["nni_moves"])
        report(rows, args.output_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
