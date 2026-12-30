#!/usr/bin/env python3
"""Paired S3 UPGMA versus partition-DP comparison on 2000-taxon R1/R2."""
import argparse
import csv
import json
from pathlib import Path
import re
import shutil
import subprocess

import benchmark_java_cpp as bench


METHODS = (
    ("s3-default", "S3 / UPGMA groups", "cpp/bin/stelar-pro-cpp"),
    ("s3-partition-dp", "S3 / triplet-DP groups", "cpp/temporary-builds/s3-partition-dp/bin/stelar-pro-cpp-s3-partition-dp"),
)


def enrich(row):
    log = Path(row["log"]).read_text()
    stats = json.loads(Path(row["tree"] + ".stats.json").read_text())
    row.update(stats=stats, rf_percent=100 * row["rf"]["rf_rate"],
               peak_ram_mib=row["peak_rss_kib"] / 1024,
               final_total_splits=stats["splits"],
               guide_preparation_seconds=stats["candidate_seconds"],
               total_scored_splits=sum(row["weight_calls"]),
               all_weight_seconds=sum(row["weight_seconds"]),
               final_weight_seconds=row["weight_seconds"][-1])
    row["placement_seconds"] = sum(map(float, re.findall(
        r"S3 fixed-backbone placements: ([\d.eE+-]+) s", log)))
    row["group_seconds"] = sum(map(float, re.findall(
        r"S3 partition (?:matrix accumulation|tree construction and attachment): ([\d.eE+-]+) s", log)))
    row["nni_seconds"] = sum(map(float, re.findall(
        r"S3 triplet NNI refinement: ([\d.eE+-]+) s", log)))
    row["preprocessing_seconds"] = sum(map(float, re.findall(
        r"Gene preprocessing \(resolution \+ rooting/tagging\): ([\d.eE+-]+) s", log)))
    row["nni_moves_per_round"] = list(map(int, re.findall(r"S3 triplet NNI: (\d+) improving moves", log)))
    row["groups_per_round"] = list(map(int, re.findall(r"S3 round \d+/\d+: \d+ placements in (\d+) groups", log)))
    row["partition_dp_sizes"] = list(map(int, re.findall(r"S3 partition triplet DP: (\d+) taxa", log)))
    calls, backbone_seconds = [], 0.0
    group = False
    for line in log.splitlines():
        if "S3 partition triplet DP:" in line:
            group = True
        phase = re.search(r"S3 backbone (restriction and observations|candidate preparation|scoring and DP): ([\d.eE+-]+) s", line)
        if phase:
            if not group:
                backbone_seconds += float(phase[2])
            if phase[1] == "scoring and DP":
                group = False
        weight = re.search(r"Weight calculation: (\d+) scored splits; (\w+) ([\d.eE+-]+) s", line)
        if weight:
            calls.append(dict(kind="group" if group else "backbone", splits=int(weight[1]),
                              backend=weight[2], seconds=float(weight[3])))
    if not calls:
        raise RuntimeError("Missing weight calls")
    calls[-1]["kind"] = "final"
    row["categorized_weight_calls"] = calls
    row["backbone_seconds"] = backbone_seconds
    for kind in ("backbone", "group", "final"):
        subset = [call for call in calls if call["kind"] == kind]
        row[kind + "_weight_calls"] = len(subset)
        row[kind + "_scored_splits"] = sum(call["splits"] for call in subset)
        row[kind + "_weight_seconds"] = sum(call["seconds"] for call in subset)
    assert row["final_scored_splits"] == stats["scored_splits"]
    assert row["backbone_weight_calls"] == 4
    assert row["group_weight_calls"] == len(row["partition_dp_sizes"])
    assert len(row["groups_per_round"]) == 4
    assert all(call["backend"] == "CUDA" for call in calls)
    return row


def report(work):
    rows = []
    for rep in ("R1", "R2"):
        for name, label, _ in METHODS:
            path = work / rep / name / "row.json"
            if path.exists():
                row = json.loads(path.read_text())
                if row["exit_code"] == 0:
                    row = enrich(row)
                rows.append(dict(row, label=label))
    bench.save(work / "results.json", rows)
    good = [row for row in rows if row["exit_code"] == 0]
    fields = ["replicate", "method", "wall_seconds", "rf_percent", "peak_ram_mib", "gpu_peak_sampled_mib", "candidate_clusters", "final_total_splits", "final_scored_splits", "backbone_scored_splits", "group_scored_splits", "total_scored_splits", "all_weight_seconds", "guide_preparation_seconds", "preprocessing_seconds", "backbone_seconds", "placement_seconds", "group_seconds", "nni_seconds", "final_weight_seconds", "backbone_weight_calls", "group_weight_calls", "groups_per_round", "partition_dp_sizes", "nni_moves_per_round", "final_score", "exit_code", "log", "tree"]
    with (work / "results.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fields)
        writer.writeheader()
        writer.writerows({key: row.get(key) for key in fields} for row in rows)
    lines = ["# Current C++ S3: UPGMA groups versus triplet-DP groups", "",
        "Dataset: taxa2000_gt1000_dup1_loss0.1_pop45800000, R1/R2, 1,000 gene families, 2,001 labels including simulator outgroup. Fresh sequential GPU runs on the same host; I2, strict CUDA, 28 CPU threads, four guide rounds, default seed and NNI settings, cross-tree off. Executables rebuilt from the same current production source (HEAD a73ce82). One run per method/replicate; these timings are not medians. Wall time includes preprocessing, parsing and inference, but excludes compilation, RF evaluation and benchmark setup.", "",
        "Default S3 uses local triplet-similarity UPGMA group trees. The existing temporary alternative replaces each group of at least three taxa with the same subset-local duplication-scope candidate/observation/DP recipe as a backbone; groups of one or two taxa are direct. It reuses the observed full-gene DISCO pool with intersected scopes, rather than running DISCO anew after restriction. Both still run final DP only on the four full guide trees; local group splits are NOT added directly to that final candidate pool. No inference code was changed for this benchmark.", "",
        "| Rep | Method | Wall s | RF error | Peak RAM MiB | Sampled VRAM MiB | Final candidate clades | Final scored splits | All calls: scored splits | All CUDA weights s |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for r in good:
        lines.append(f"| {r['replicate']} | {r['label']} | {r['wall_seconds']:.2f} | {r['rf_percent']:.3f}% | {r['peak_ram_mib']:.1f} | {r['gpu_peak_sampled_mib']} | {r['candidate_clusters']:,} | {r['final_scored_splits']:,} | {r['total_scored_splits']:,} | {r['all_weight_seconds']:.2f} |")
    lines += ["", "Final candidate clades are eligible unique non-root clades (including admitted singletons). All-calls split counts sum backbone, local group and final weight calls; duplicates across calls count again because they are separate subset objectives. GPU memory is nvidia-smi process-attributed sampling every 0.25 seconds, a lower bound on actual peak; RAM is GNU-time whole-process peak RSS. These quantities are not added together. Placement CUDA buffers live only briefly (roughly 0.1 s in these runs), so this sampling can miss their peak entirely. In particular, the lower VRAM samples of the alternative do NOT establish a GPU-memory saving: its placement code and workload are unchanged.", "",
        "## Timing breakdown (seconds, summed over four guide rounds)", "",
        "| Rep | Method | Preprocessing | Backbone restriction/candidates/scoring/DP | Placement | Group matrix/tree/attachment | NNI | Final GPU weights |",
        "|---|---|---:|---:|---:|---:|---:|---:|"]
    for r in good:
        lines.append(f"| {r['replicate']} | {r['label']} | {r['preprocessing_seconds']:.2f} | {r['backbone_seconds']:.2f} | {r['placement_seconds']:.2f} | {r['group_seconds']:.2f} | {r['nni_seconds']:.2f} | {r['final_weight_seconds']:.2f} |")
    lines += ["", "The group time for the alternative includes all group restrictions, local observation/candidate construction, GPU weights and DP. It must not be added again to its group-weight time. The breakdown omits shared original observations, colour/dense index setup, parsing, final DP and other overhead, so does not sum exactly to total wall time.", "",
        "## Scoring work", "",
        "| Rep | Method | Backbone calls | Backbone splits | Group calls | Group splits | Final calls | Final splits | Groups per round | NNI moves per round |",
        "|---|---|---:|---:|---:|---:|---:|---:|---|---|"]
    for r in good:
        lines.append(f"| {r['replicate']} | {r['label']} | {r['backbone_weight_calls']} | {r['backbone_scored_splits']:,} | {r['group_weight_calls']} | {r['group_scored_splits']:,} | {r['final_weight_calls']} | {r['final_scored_splits']:,} | {r['groups_per_round']} | {r['nni_moves_per_round']} |")
    lines += ["", "## Exact scores and paired output comparison", ""]
    for rep in ("R1", "R2"):
        pair = [r for r in good if r["replicate"] == rep]
        if len(pair) == 2:
            a, b = pair
            comparison = bench.asdict(bench.compare_newicks(bench.read_tree(Path(a["tree"])), bench.read_tree(Path(b["tree"])) ))
            lines.append(f"- {rep}: default score {a['final_score']}; alternative score {b['final_score']}. Output-vs-output raw unrooted RF = {comparison['raw_rf']}. Alternative/default wall-time ratio = {b['wall_seconds']/a['wall_seconds']:.3f}.")
    lines += ["", "Full data: [results.csv](results.csv), [results.json](results.json), [manifest.json](manifest.json). Per-run commands, logs, trees, stats, resource metrics and VRAM samples are in R1/ and R2/. Archived executables are in binaries/. Progress: current.json."]
    (work / "SUMMARY.md").write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=28)
    parser.add_argument("--timeout", type=float, default=14400)
    parser.add_argument("--report-only", action="store_true")
    args = parser.parse_args()
    args.work = args.work.resolve()
    args.work.mkdir(parents=True, exist_ok=True)
    if args.report_only:
        report(args.work)
        return
    args.intersection, args.sample_interval, args.xmx = "I2", 0.25, "unused"
    archive = args.work / "binaries"
    archive.mkdir(exist_ok=True)
    binaries = {}
    for name, _, relative in METHODS:
        source = bench.ROOT / relative
        saved = archive / source.name
        if saved.exists() and bench.digest(saved) != bench.digest(source):
            raise RuntimeError(f"Binary changed: {saved}; use a new output folder")
        if not saved.exists():
            shutil.copy2(source, saved)
        binaries[name] = dict(path=str(saved), sha256=bench.digest(saved))
    base = bench.ROOT.parent / "data/taxa2000_gt1000_dup1_loss0.1_pop45800000"
    cases = []
    for rep in ("R1", "R2"):
        source, truth = base / rep / "stelar-pro/all_gt_stripped.trees", base / rep / "species-tree/s_tree.trees"
        cases.append(dict(dataset="taxa2000_gt1000_dup1_loss0.1_pop45800000", replicate=rep,
            input=str(source), truth=str(truth), output=str(args.work / rep),
            input_sha256=bench.digest(source), truth_sha256=bench.digest(truth)))
    source_files = ["cpp/src/main.cpp", "cpp/src/core.cpp", "cpp/src/indexed.cpp", "cpp/src/s4.cpp", "cpp/src/s6.cpp", "cpp/cuda/backend.cu", "cpp/temporary-builds/s3-partition-dp/partition_dp.inc", "cpp/temporary-builds/s3-partition-dp/generate_overlay.py", "cpp/temporary-builds/s3-partition-dp/build/s6.cpp"]
    bench.save(args.work / "manifest.json", dict(cases=cases, binaries=binaries,
        source_head=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=bench.ROOT, text=True).strip(),
        source_hashes={p: bench.digest(bench.ROOT / p) for p in source_files},
        threads=args.threads, intersection=args.intersection, rounds=4, cross_tree=False,
        gpu=subprocess.check_output(["nvidia-smi", "--query-gpu=name,driver_version,memory.total", "--format=csv,noheader"], text=True).strip()))
    for case in cases:
        for name, _, _ in METHODS:
            args.native = Path(binaries[name]["path"])
            row = bench.run_one(case, (name, "cpp", "s3"), args,
                dict(cpp_binary_sha256=binaries[name]["sha256"], native_backend_sha256="native-cpp"))
            report(args.work)
            if row["exit_code"]:
                raise RuntimeError(f"Inference failed: {row['log']}")
    bench.save(args.work / "current.json", dict(status="complete", runs=4))


if __name__ == "__main__":
    main()
