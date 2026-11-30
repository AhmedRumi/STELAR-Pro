#!/usr/bin/env python3
"""Sequential I2 s2/s3 replay against saved I1 sim200_dup1_loss1 runs."""
from __future__ import annotations

import argparse
import csv
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import signal
import statistics
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "cpp/test"))
import benchmark_java_cpp as bench

BASE = ROOT.parent / "data/sim200_500/sim200_dup1_loss1"
I1_DIR = BASE / "stelar-cpp-java-s2-s3-20261127"
TIME_FORMAT = bench.TIME_FORMAT


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path: Path, data) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    pending = path.with_suffix(path.suffix + ".tmp")
    pending.write_text(json.dumps(data, indent=2) + "\n")
    pending.replace(path)


def run(rep: str, mode: str, args, binary_sha: str) -> dict:
    source = BASE / "stelar-astral-first10-20261020" / rep / "input_species_labels.tre"
    truth = BASE / rep / "s_trees.tree"
    old = json.loads((I1_DIR / rep / f"cpp-{mode}" / "row.json").read_text())
    if old["exit_code"] != 0 or old["signature"]["input_sha256"] != sha(source):
        raise RuntimeError(f"I1 baseline missing or input differs: {rep} {mode}")
    folder = args.output / rep / f"cpp-{mode}-I2"
    folder.mkdir(parents=True, exist_ok=True)
    tree = folder / "species.tree"
    command = [str(args.native), "--input", str(source), "--output", str(tree),
               "--search-space", mode, "--intersection", "I2", "--gpu-strict",
               "--threads", str(args.threads)]
    signature = {"command": command, "binary_sha256": binary_sha,
                 "input_sha256": sha(source), "truth_sha256": sha(truth)}
    rowfile = folder / "row.json"
    if rowfile.exists() and tree.exists():
        prior = json.loads(rowfile.read_text())
        if prior.get("signature") == signature and prior.get("exit_code") == 0:
            print("REUSE", rep, mode, flush=True)
            return prior
    others = bench.foreign_inference()
    if others:
        raise RuntimeError(f"Inference already active: {others}")
    logfile, timefile = folder / "terminal.log", folder / "resource.txt"
    timed = ["/usr/bin/time", "-f", TIME_FORMAT, "-o", str(timefile), *command]
    save(folder / "command.json", timed)
    save(args.output / "current.json", {"status": "starting", "replicate": rep,
                                        "mode": mode, "log": str(logfile)})
    print("START", rep, mode, str(logfile), flush=True)
    started = time.monotonic()
    peak_gpu = None
    samples = 0
    timed_out = False
    with logfile.open("w") as log, (folder / "gpu_samples.csv").open("w") as gpu:
        writer = csv.writer(gpu)
        writer.writerow(["elapsed_seconds", "process_tree_gpu_mib"])
        proc = subprocess.Popen(timed, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT,
                                start_new_session=True)
        save(args.output / "current.json", {"status": "running", "replicate": rep,
                                            "mode": mode, "pid": proc.pid, "log": str(logfile)})
        try:
            while proc.poll() is None:
                elapsed = time.monotonic() - started
                if elapsed > args.timeout:
                    timed_out = True
                    os.killpg(proc.pid, signal.SIGTERM)
                    try:
                        proc.wait(timeout=5)
                    except subprocess.TimeoutExpired:
                        os.killpg(proc.pid, signal.SIGKILL)
                        proc.wait()
                    break
                sample = bench.gpu_sample(bench.descendants(proc.pid))
                if sample is not None:
                    samples += 1
                    peak_gpu = max(peak_gpu or 0, sample)
                    writer.writerow([f"{elapsed:.4f}", sample])
                    gpu.flush()
                time.sleep(args.sample_interval)
        except BaseException:
            if proc.poll() is None:
                os.killpg(proc.pid, signal.SIGTERM)
                proc.wait()
            raise
        code = 124 if timed_out else proc.wait()
    row = {"replicate": rep, "mode": mode, "intersection": "I2", "signature": signature,
           "tree": str(tree), "log": str(logfile), "gpu_peak_sampled_mib": peak_gpu,
           "gpu_samples": samples, "exit_code": code, **bench.parse_metrics(timefile)}
    row["exit_code"] = code
    if code == 0:
        contents = logfile.read_text()
        stats = json.loads(Path(str(tree) + ".stats.json").read_text())
        row["rf"] = bench.asdict(bench.compare_newicks(bench.read_tree(tree), bench.read_tree(truth)))
        row["final_score"] = str(bench.score(contents))
        row["candidate_clusters"] = stats["clusters"]
        row["weight_calls"] = list(map(int, re.findall(r"Weight calculation: (\d+) scored splits", contents)))
        row["weight_seconds"] = list(map(float, re.findall(
            r"Weight calculation: \d+ scored splits; \w+ ([0-9.]+) s", contents)))
        row["final_scored_splits"] = row["weight_calls"][-1]
        row["matches_I1"] = {
            "rooted_topology": bench.topology(bench.read_tree(tree)) == bench.topology(bench.read_tree(Path(old["tree"]))),
            "final_score": row["final_score"] == old["final_score"],
            "weight_calls": row["weight_calls"] == old["weight_calls"],
            "candidate_clusters": row["candidate_clusters"] == old["candidate_clusters"],
            "rf": row["rf"]["raw_rf"] == old["rf"]["raw_rf"],
        }
    save(rowfile, row)
    print("DONE", rep, mode, code, row.get("wall_seconds"),
          row.get("rf", {}).get("rf_rate"), row.get("matches_I1"), flush=True)
    return row


def report(args, rows: list[dict]) -> None:
    save(args.output / "results.json", rows)
    with (args.output / "results.csv").open("w") as out:
        fields = ["replicate", "mode", "intersection", "rf_rate", "raw_rf", "max_rf",
                  "wall_seconds", "peak_rss_mib", "gpu_peak_sampled_mib",
                  "candidate_clusters", "final_scored_splits", "weight_seconds_total",
                  "final_score", "exit_code", "same_rooted_topology", "same_score", "same_weight_calls"]
        writer = csv.DictWriter(out, fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({"replicate": row["replicate"], "mode": row["mode"],
                             "intersection": "I2", "rf_rate": row.get("rf", {}).get("rf_rate"),
                             "raw_rf": row.get("rf", {}).get("raw_rf"),
                             "max_rf": row.get("rf", {}).get("max_rf"),
                             "wall_seconds": row.get("wall_seconds"),
                             "peak_rss_mib": row.get("peak_rss_kib", 0) / 1024,
                             "gpu_peak_sampled_mib": row.get("gpu_peak_sampled_mib"),
                             "candidate_clusters": row.get("candidate_clusters"),
                             "final_scored_splits": row.get("final_scored_splits"),
                             "weight_seconds_total": sum(row.get("weight_seconds", [])),
                             "final_score": row.get("final_score"), "exit_code": row["exit_code"],
                             "same_rooted_topology": row.get("matches_I1", {}).get("rooted_topology"),
                             "same_score": row.get("matches_I1", {}).get("final_score"),
                             "same_weight_calls": row.get("matches_I1", {}).get("weight_calls")})
    lines = ["# C++ I1 versus I2, sim200_dup1_loss1, estimated genes", "",
             f"I2 completed: {len(rows)}/20. One run at a time, strict GPU, {args.threads} threads.",
             "I1 measurements are the completed 2026-11-27 runs on this host. Times are wall-clock per inference, including rooting/tagging. Peak GPU RAM is process-attributed sampling.", "",
             "| Mode | Intersection | n | Mean RF | Mean time (s) | Mean peak RSS (MiB) | Mean GPU RAM (MiB) | Mean scored splits |",
             "|---|---|---:|---:|---:|---:|---:|---:|"]
    for mode, java_mode in (("s2", "S4"), ("s3", "S6")):
        for intersection in ("I1", "I2", "Java"):
            group = ([json.loads((I1_DIR / f"{i:02d}" / f"cpp-{mode}" / "row.json").read_text()) for i in range(1, 11)]
                     if intersection == "I1" else
                     [r for r in rows if r["mode"] == mode and r["exit_code"] == 0]
                     if intersection == "I2" else
                     [json.loads((I1_DIR / f"{i:02d}" / f"java-{java_mode}" / "row.json").read_text()) for i in range(1, 11)])
            if not group:
                continue
            avg = lambda field: statistics.fmean(r[field] for r in group)
            gpu = [r["gpu_peak_sampled_mib"] for r in group if r.get("gpu_peak_sampled_mib") is not None]
            label = f"C++ {mode} {intersection}" if intersection != "Java" else f"Java {java_mode}"
            lines.append(f"| {label} | {intersection if intersection != 'Java' else '—'} | {len(group)} | {statistics.fmean(r['rf']['rf_rate'] for r in group):.4%} | {avg('wall_seconds'):.2f} | {avg('peak_rss_kib') / 1024:.1f} | {statistics.fmean(gpu) if gpu else float('nan'):.1f} | {avg('final_scored_splits'):.1f} |")
    failures = [(r["replicate"], r["mode"], r.get("matches_I1")) for r in rows
                if r["exit_code"] != 0 or not all(r.get("matches_I1", {}).values())]
    lines += ["", f"I1/I2 per-replicate parity failures: {len(failures)}.",
              "Comparison checks rooted topology, exact final score, every weight-call split count, candidate count, and RF.",
              "The I1 and Java measurements are saved 2026-11-27 runs; I2 was measured 2026-11-30. Compare times cautiously if host load changed.",
              "", "See results.csv and replicate folders for per-run logs, resources, trees and GPU samples."]
    if failures:
        lines.append(f"Failures: {failures}")
    (args.output / "SUMMARY.md").write_text("\n".join(lines) + "\n")


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=BASE / "stelar-cpp-i1-i2-20261130")
    p.add_argument("--native", type=Path, default=ROOT / "cpp/bin/stelar-pro-cpp")
    p.add_argument("--threads", type=int, default=28)
    p.add_argument("--timeout", type=float, default=1800)
    p.add_argument("--sample-interval", type=float, default=.25)
    args = p.parse_args()
    args.native = args.native.resolve()
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=True)
    binary_sha = sha(args.native)
    save(args.output / "manifest.json", {"created": datetime.now().isoformat(),
         "native": str(args.native), "binary_sha256": binary_sha, "threads": args.threads,
         "baseline": str(I1_DIR), "baseline_results_sha256": sha(I1_DIR / "results.csv")})
    rows = []
    for i in range(1, 11):
        for mode in ("s2", "s3"):
            row = run(f"{i:02d}", mode, args, binary_sha)
            rows.append(row)
            report(args, rows)
            if row["exit_code"] != 0:
                return 1
    save(args.output / "current.json", {"status": "complete", "runs": len(rows)})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
