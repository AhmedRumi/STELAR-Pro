#!/usr/bin/env python3
"""Paired 2000-taxon S3 benchmark of preprocessing admission budgets."""
import argparse
import json
from pathlib import Path
import re
import shutil
import statistics

import benchmark_java_cpp as bench


def cases(work):
    base = bench.ROOT.parent / "data/taxa2000_gt1000_dup1_loss0.1_pop45800000"
    result = []
    for rep in ("R1", "R2"):
        source = base / rep
        result.append(dict(dataset="taxa2000_dup1_loss0.1", replicate=rep,
                           input=str(source / "stelar-pro/all_gt_stripped.trees"),
                           truth=str(source / "species-tree/s_tree.trees"),
                           output=str(work / rep)))
    for case in result:
        for key in ("input", "truth"):
            case[key + "_sha256"] = bench.digest(Path(case[key]))
    return result


def report(work, all_cases):
    rows = []
    for case in all_cases:
        for stage in ("before", "after"):
            path = Path(case["output"]) / stage / "row.json"
            if not path.exists():
                continue
            row = json.loads(path.read_text())
            log = Path(row["log"]).read_text()
            match = re.search(r"Gene preprocessing \(resolution \+ rooting/tagging\): ([0-9.]+) s", log)
            row["preprocessing_seconds"] = float(match.group(1)) if match else None
            match = re.search(r"peak admitted parallel families (\d+)", log)
            row["admitted_parallel_families"] = int(match.group(1)) if match else None
            row["quota_mib"] = 64 if stage == "before" else 256
            rows.append(row)
    bench.save(work / "results.json", rows)
    lines = ["# S3 preprocessing admission: 64 vs 256 MiB", "",
             "Paired fresh runs on one host, 2000-taxon R1/R2, identical species-mapped inputs, "
             "I2, strict GPU, 28 CPU threads, default S3 settings. GNU-time wall and peak RSS; "
             "VRAM is sampled process-attributed memory.", "",
             "| Replicate | Budget MiB | Wall s | Preprocess s | Peak RAM MiB | "
             "Peak GPU MiB | Parallel families | RF | Final splits |",
             "|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for case in all_cases:
        pair = {}
        for stage in ("before", "after"):
            row = next((r for r in rows if r["replicate"] == case["replicate"] and
                        r["method"] == stage), None)
            if row is None or row["exit_code"] != 0:
                continue
            pair[stage] = row
            gpu = row.get("gpu_peak_sampled_mib")
            lines.append(f"| {case['replicate']} | {row['quota_mib']} | "
                         f"{row['wall_seconds']:.2f} | {row['preprocessing_seconds']:.2f} | "
                         f"{row['peak_rss_kib']/1024:.1f} | "
                         f"{gpu if gpu is not None else 'N/A'} | "
                         f"{row['admitted_parallel_families']} | "
                         f"{row['rf']['rf_rate']:.3%} | {row['final_scored_splits']} |")
        if len(pair) == 2:
            before, after = pair["before"], pair["after"]
            same_tree = (bench.topology(bench.read_tree(Path(before["tree"]))) ==
                         bench.topology(bench.read_tree(Path(after["tree"]))))
            lines.append(f"| {case['replicate']} parity | | | | | | | "
                         f"topology={same_tree}; score={before['final_score'] == after['final_score']}; "
                         f"weights={before['weight_calls'] == after['weight_calls']} | |")
    if len(rows) == 4 and all(r["exit_code"] == 0 for r in rows):
        group = {stage: [r for r in rows if r["method"] == stage]
                 for stage in ("before", "after")}
        lines += ["", "Mean over R1/R2:"]
        for stage in ("before", "after"):
            subset = group[stage]
            lines.append(f"- {stage} ({subset[0]['quota_mib']} MiB): "
                         f"{statistics.fmean(r['wall_seconds'] for r in subset):.2f} s wall, "
                         f"{statistics.fmean(r['preprocessing_seconds'] for r in subset):.2f} s preprocessing, "
                         f"{statistics.fmean(r['peak_rss_kib'] for r in subset)/1024:.1f} MiB peak RSS.")
    lines += ["", "Commands, logs, resource measurements, trees and per-run JSON are under R1/R2."]
    (work / "SUMMARY.md").write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before", type=Path, required=True)
    parser.add_argument("--after", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=28)
    parser.add_argument("--timeout", type=float, default=7200)
    args = parser.parse_args()
    args.work = args.work.resolve()
    args.work.mkdir(parents=True, exist_ok=True)
    args.intersection, args.sample_interval, args.xmx = "I2", 0.5, "unused"
    all_cases = cases(args.work)
    archive_dir = args.work / "binaries"
    archive_dir.mkdir(exist_ok=True)
    binaries = {}
    for stage, path in (("before", args.before), ("after", args.after)):
        archived = archive_dir / f"{stage}-s3"
        if not archived.exists() or bench.digest(archived) != bench.digest(path):
            shutil.copy2(path, archived)
        binaries[stage] = dict(source_path=str(path.resolve()),
                               archived_path=str(archived), sha256=bench.digest(path))
    bench.save(args.work / "manifest.json", dict(cases=all_cases, threads=args.threads,
                                                  binaries=binaries))
    for case in all_cases:
        for stage, binary in (("before", args.before), ("after", args.after)):
            args.native = binary.resolve()
            manifest = dict(cpp_binary_sha256=bench.digest(args.native),
                            native_backend_sha256="native-cpp")
            row = bench.run_one(case, (stage, "cpp", "s3"), args, manifest)
            report(args.work, all_cases)
            if row["exit_code"]:
                raise RuntimeError(f"{case['replicate']} {stage} failed: {row['log']}")


if __name__ == "__main__":
    main()
