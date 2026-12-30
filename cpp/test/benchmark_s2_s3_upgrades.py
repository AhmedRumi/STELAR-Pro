#!/usr/bin/env python3
"""Paired fresh S2/S3 runs on sim500_dup0_ILS25 replicate 01."""
import argparse
import csv
import json
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import sys

import benchmark_java_cpp as bench


def enrich(row):
    log = Path(row["log"]).read_text()
    row["placement_seconds"] = sum(map(float, re.findall(
        r"S3 fixed-backbone placements: ([0-9.eE+-]+) s", log)))
    row["nni_seconds"] = sum(map(float, re.findall(
        r"S3 triplet NNI refinement: ([0-9.eE+-]+) s", log)))
    row["weight_seconds_total"] = sum(row.get("weight_seconds", []))
    return row


def report(work, repeats):
    rows, checks = [], []
    for repeat in range(1, repeats + 1):
        for mode in ("s2", "s3"):
            pair = {}
            for stage in ("previous", "current"):
                path = work / f"run-{repeat}" / f"{stage}-{mode}" / "row.json"
                if path.exists():
                    row = enrich(json.loads(path.read_text()))
                    row["repeat"] = repeat
                    rows.append(row)
                    if row["exit_code"] == 0:
                        pair[stage] = row
            if len(pair) == 2:
                old, new = pair["previous"], pair["current"]
                checks.append(dict(mode=mode, repeat=repeat,
                    same_topology=bench.topology(bench.read_tree(Path(old["tree"]))) ==
                                  bench.topology(bench.read_tree(Path(new["tree"]))),
                    same_tree_bytes=Path(old["tree"]).read_bytes() == Path(new["tree"]).read_bytes(),
                    same_score=old["final_score"] == new["final_score"],
                    same_splits=old["weight_calls"] == new["weight_calls"],
                    same_candidates=old["candidate_clusters"] == new["candidate_clusters"]))
    bench.save(work / "results.json", rows)
    bench.save(work / "parity.json", checks)
    fields = ["method", "repeat", "wall_seconds", "weight_seconds_total", "placement_seconds",
              "nni_seconds", "peak_rss_mib", "gpu_peak_sampled_mib", "rf_rate",
              "final_scored_splits", "weight_calls", "final_score", "exit_code"]
    with (work / "results.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fields)
        writer.writeheader()
        for row in rows:
            out = {k: row.get(k) for k in fields}
            out["peak_rss_mib"] = row.get("peak_rss_kib", 0) / 1024
            out["rf_rate"] = row.get("rf", {}).get("rf_rate")
            writer.writerow(out)
    lines = ["# S2/S3 upgrades: sim500_dup0_ILS25, replicate 01", "",
             "Previous = archived December 9 build (e98f230 C++ source, also unchanged in 36e0f6c). "
             "Current = 53f9caa. Fresh sequential runs, I2, strict GPU, 28 CPU threads; "
             "default candidate settings and four S3 guides. Run order alternates by repeat. "
             "Reported values are medians across repeats. Compilation, species-label normalization "
             "and RF calculation are excluded; resolution/rooting/tagging and inference are timed. "
             "Input: 1000 estimated gene trees, 501 species including simulator outgroup.", "",
             "| Method | Runs | Wall s | CUDA weights s | Placement s | NNI s | Peak RAM MiB | "
             "Sampled GPU MiB | RF | Final scored splits |",
             "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for mode in ("s2", "s3"):
        for stage in ("previous", "current"):
            group = [r for r in rows if r["method"] == f"{stage}-{mode}" and r["exit_code"] == 0]
            if not group:
                continue
            median = lambda key: statistics.median(r[key] for r in group)
            gpu = [r["gpu_peak_sampled_mib"] for r in group if r.get("gpu_peak_sampled_mib") is not None]
            gpu_text = f"{statistics.median(gpu):.0f}" if gpu else "unavailable"
            lines.append(f"| {mode} {stage} | {len(group)} | {median('wall_seconds'):.3f} | "
                f"{median('weight_seconds_total'):.3f} | {median('placement_seconds'):.3f} | "
                f"{median('nni_seconds'):.3f} | {median('peak_rss_kib')/1024:.1f} | {gpu_text} | "
                f"{statistics.median(r['rf']['rf_rate'] for r in group):.4%} | "
                f"{median('final_scored_splits'):.0f} |")
    lines += ["", f"Exact old/new parity comparisons: {json.dumps(checks)}", "",
              "VRAM is process-attributed sampling at 0.1-second intervals, a lower bound on peak. "
              "Per-run logs, commands, resources, output trees and JSON live in run-*/ folders. "
              "Manifest records input and executable hashes; binaries are archived in binaries/."]
    (work / "SUMMARY.md").write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--previous", type=Path, required=True)
    parser.add_argument("--current", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--threads", type=int, default=28)
    parser.add_argument("--timeout", type=float, default=1800)
    args = parser.parse_args()
    args.work = args.work.resolve()
    args.work.mkdir(parents=True, exist_ok=True)
    args.intersection, args.sample_interval, args.xmx = "I2", 0.1, "unused"
    data = bench.ROOT.parent / "data/sim200_500/sim500_dup0_ILS25/01"
    source = args.work / "input_species_labels.tre"
    subprocess.run([sys.executable, str(bench.ROOT / "scripts/prepare_gdl_input.py"),
                    "--input", str(data / "est_g_trees.trees"),
                    "--reference", str(data / "s_trees.tree"), "--output", str(source),
                    "--metadata", str(args.work / "input_metadata.json"), "--expected-genes", "1000"],
                   cwd=bench.ROOT, check=True)
    archive = args.work / "binaries"
    archive.mkdir(exist_ok=True)
    binaries = {}
    for stage in ("previous", "current"):
        binary = getattr(args, stage).resolve()
        saved = archive / stage
        if binary != saved:
            shutil.copy2(binary, saved)
        binaries[stage] = dict(path=str(saved), sha256=bench.digest(saved))
    case_base = dict(dataset="sim500_dup0_ILS25", replicate="01", input=str(source),
                     truth=str(data / "s_trees.tree"), input_sha256=bench.digest(source),
                     truth_sha256=bench.digest(data / "s_trees.tree"))
    bench.save(args.work / "manifest.json", dict(case=case_base, binaries=binaries,
        previous_source="e98f230 (same C++ source as 36e0f6c)", current_source="53f9caa",
        threads=args.threads, repeats=args.repeats,
        gpu=subprocess.check_output(["nvidia-smi", "--query-gpu=name,driver_version,memory.total",
                                     "--format=csv,noheader"], text=True).strip()))
    for repeat in range(1, args.repeats + 1):
        for mode in ("s2", "s3"):
            stages = ("previous", "current") if repeat % 2 else ("current", "previous")
            for stage in stages:
                args.native = Path(binaries[stage]["path"])
                case = dict(case_base, output=str(args.work / f"run-{repeat}"))
                signature = dict(cpp_binary_sha256=binaries[stage]["sha256"], native_backend_sha256="native-cpp")
                row = bench.run_one(case, (f"{stage}-{mode}", "cpp", mode), args, signature)
                report(args.work, args.repeats)
                if row["exit_code"]:
                    raise RuntimeError(f"{mode} {stage} failed: {row['log']}")
    bench.save(args.work / "current.json", dict(status="complete", runs=4 * args.repeats))


if __name__ == "__main__":
    main()
