#!/usr/bin/env python3
"""Sequential current-versus-updated C++ S2/S3 GPU benchmark."""
import argparse
import csv
import json
from pathlib import Path
import re
import statistics

import benchmark_java_cpp as bench

TAG = "stelar-cpp-s3-nni16-vram-20261209"
ROOT = bench.ROOT


def cases():
    small = ROOT.parent / "data/sim200_500/sim500_dup1_loss0.1"
    large = ROOT.parent / "data/taxa2000_gt1000_dup1_loss0.1_pop45800000"
    result = []
    for number in range(1, 6):
        rep = f"{number:02d}"
        source = (small / "stelar-s2-s4-astral-first2-20261103" / rep /
                  "input_species_labels.tre" if number <= 2 else
                  small / "stelar-s1-strict-nos1-astral-first5-20261104" / rep /
                  "input_species_labels.tre")
        result.append(dict(dataset="sim500_dup1_loss0.1", replicate=rep,
                           input=str(source), truth=str(small / rep / "s_trees.tree"),
                           output=str(small / TAG / rep)))
    for rep in ("R1", "R2"):
        base = large / rep
        result.append(dict(dataset=f"taxa2000_{rep}", replicate=rep,
                           input=str(base / "stelar-pro/all_gt_stripped.trees"),
                           truth=str(base / "species-tree/s_tree.trees"),
                           output=str(base / "stelar-pro" / TAG)))
    for case in result:
        for key in ("input", "truth"):
            case[key + "_sha256"] = bench.digest(Path(case[key]))
    return result


def enrich(row):
    if row["exit_code"]:
        return row
    log = Path(row["log"]).read_text()
    row["nni_moves"] = list(map(int, re.findall(
        r"S3 triplet NNI: (\d+) improving moves", log)))
    row["nni_seconds"] = sum(map(float, re.findall(
        r"S3 triplet NNI refinement: ([0-9.eE+-]+) s", log)))
    row["placement_seconds"] = sum(map(float, re.findall(
        r"S3 fixed-backbone placements: ([0-9.eE+-]+) s", log)))
    return row


def report(all_cases, work):
    rows, comparisons = [], []
    for case in all_cases:
        for mode in (("s2", "s3") if case["dataset"].startswith("sim500") else ("s3",)):
            pair = {}
            for stage in ("before", "after"):
                path = Path(case["output"]) / f"{stage}-{mode}" / "row.json"
                if path.exists():
                    row = enrich(json.loads(path.read_text()))
                    rows.append(row)
                    if row["exit_code"] == 0:
                        pair[stage] = row
            if len(pair) == 2:
                a, b = pair["before"], pair["after"]
                comparisons.append(dict(dataset=case["dataset"], replicate=case["replicate"],
                    mode=mode, same_topology=bench.topology(bench.read_tree(Path(a["tree"]))) ==
                        bench.topology(bench.read_tree(Path(b["tree"]))),
                    same_score=a["final_score"] == b["final_score"],
                    same_weights=a["weight_calls"] == b["weight_calls"],
                    same_candidates=a["candidate_clusters"] == b["candidate_clusters"],
                    same_rf=a["rf"] == b["rf"]))
    bench.save(work / "results.json", rows)
    bench.save(work / "comparisons.json", comparisons)
    fields = ["dataset", "replicate", "method", "wall_seconds", "peak_rss_mib",
              "gpu_peak_sampled_mib", "rf_rate", "final_scored_splits", "final_score",
              "nni_seconds", "nni_moves", "placement_seconds", "exit_code", "log"]
    with (work / "results.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fields)
        writer.writeheader()
        for row in rows:
            values = {key: row.get(key) for key in fields}
            values["peak_rss_mib"] = row.get("peak_rss_kib", 0) / 1024
            values["rf_rate"] = row.get("rf", {}).get("rf_rate")
            writer.writerow(values)
    lines = ["# S2/S3: previous versus NNI-16/unlimited-placement-VRAM", "",
             "Estimated species-mapped gene trees, I2, strict CUDA, 28 CPU threads, "
             "four S3 guides, sequential fresh runs on one host. Timing includes "
             "preprocessing; compilation and RF calculation are untimed. "
             "RSS is GNU-time peak, GPU RAM is sampled process-attributed memory "
             "and may be unavailable due to NVML driver mismatch.", "",
             "| Dataset | Mode/build | Runs | RF | Wall s | NNI s | Peak RAM MiB | GPU MiB | Final splits |",
             "|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    for dataset in dict.fromkeys(row["dataset"] for row in rows):
        for mode in ("s2", "s3"):
            for stage in ("before", "after"):
                group = [row for row in rows if row["dataset"] == dataset and
                         row["method"] == f"{stage}-{mode}" and row["exit_code"] == 0]
                if not group:
                    continue
                mean = lambda key: statistics.fmean(row[key] for row in group)
                gpu = [row["gpu_peak_sampled_mib"] for row in group
                       if row.get("gpu_peak_sampled_mib") is not None]
                gpu_text = f"{statistics.fmean(gpu):.1f}" if gpu else "unavailable"
                lines.append(f"| {dataset} | {mode} {stage} | {len(group)} | "
                    f"{statistics.fmean(row['rf']['rf_rate'] for row in group):.4%} | "
                    f"{mean('wall_seconds'):.2f} | {mean('nni_seconds'):.2f} | "
                    f"{mean('peak_rss_kib')/1024:.1f} | {gpu_text} | "
                    f"{mean('final_scored_splits'):.0f} |")
    lines += ["", "S2 is expected to retain exact output parity; S3 may change "
              "because the NNI search budget has changed. Per-replicate commands, "
              "metrics, trees and logs are in the run folders. Exact comparisons "
              "are in comparisons.json."]
    (work / "SUMMARY.md").write_text("\n".join(lines) + "\n")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before", type=Path, required=True)
    parser.add_argument("--after", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=28)
    parser.add_argument("--timeout", type=float, default=7200)
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()
    args.work = args.output_dir.resolve()
    args.work.mkdir(parents=True, exist_ok=True)
    args.intersection, args.sample_interval, args.xmx = "I2", .5, "unused"
    all_cases = cases()
    bench.save(args.work / "manifest.json", dict(cases=all_cases,
        binaries={stage: dict(path=str(path.resolve()), sha256=bench.digest(path))
                  for stage, path in (("before", args.before), ("after", args.after))},
        threads=args.threads))
    if not args.report_only:
        for case in all_cases:
            for mode in (("s2", "s3") if case["dataset"].startswith("sim500") else ("s3",)):
                for stage, binary in (("before", args.before), ("after", args.after)):
                    args.native = binary.resolve()
                    manifest = dict(cpp_binary_sha256=bench.digest(args.native),
                                    native_backend_sha256="native-cpp")
                    row = bench.run_one(case, (f"{stage}-{mode}", "cpp", mode), args, manifest)
                    enrich(row)
                    report(all_cases, args.work)
                    if row["exit_code"]:
                        raise RuntimeError(f"{mode} {stage} {case['replicate']} failed: {row['log']}")
    report(all_cases, args.work)


if __name__ == "__main__":
    main()
