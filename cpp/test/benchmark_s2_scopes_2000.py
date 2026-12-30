#!/usr/bin/env python3
"""Sequential current-C++ S2 scope comparison on 2000-taxon R1 and R2."""
import argparse
import csv
import json
from pathlib import Path
import re
import shutil
import subprocess

import benchmark_java_cpp as bench


METHODS = (
    ("default", "Default (strict)", "cpp/bin/stelar-pro-cpp", ()),
    ("duplication", "Duplication scope", "cpp/temporary-builds/s2-duplication-scope/bin/stelar-pro-cpp-s2-duplication", ()),
    ("top-down", "Top-down", "cpp/temporary-builds/s2-guide-topdown/bin/stelar-pro-cpp-s2-top-down", ()),
    ("exhaustive", "Default + exhaustive", "cpp/bin/stelar-pro-cpp", ("--exhaustive",)),
)


def enrich(row):
    log = Path(row["log"]).read_text()
    stats = json.loads(Path(row["tree"] + ".stats.json").read_text())
    row.update(stats=stats, total_splits=stats["splits"],
               candidate_seconds=stats["candidate_seconds"],
               weight_seconds_total=sum(row["weight_seconds"]),
               rf_percent=row["rf"]["rf_rate"] * 100,
               peak_ram_mib=row["peak_rss_kib"] / 1024)
    patterns = (
        (r"DISCO: (\d+) families -> (\d+) retained components; (\d+) duplication cuts; (\d+) components below four leaves discarded",
         ("families", "disco_components", "duplication_cuts", "discarded_components")),
        (r"DISCO scopes: (\d+) components already complete; (\d+) leaves inserted; (\d+) outside-scope insertions avoided\. Candidates: \+(\d+) DISCO, \+(\d+) UPGMA; (\d+) unique local splits",
         ("already_complete", "inserted_leaves", "excluded_insertions", "disco_new_sets", "upgma_new_sets", "construction_splits")),
        (r"Experimental top-down scopes: (\d+) bottom-up guide LCA merges; (\d+) observed duplication insertions; (\d+) inferred additions/passes; (\d+) speciation exclusions; (\d+) top insertions; (\d+) retained-component insertions",
         ("guide_lca_merges", "observed_duplication_insertions", "inherited_additions_passes", "speciation_exclusions", "top_insertions", "retained_scope_insertions")),
    )
    for pattern, keys in patterns:
        found = re.search(pattern, log)
        if found:
            row.update(zip(keys, map(int, found.groups())))
    stages = re.search(r"Candidate stages: DISCO ([\d.eE+-]+) s, triplet similarity ([\d.eE+-]+) s, completion anchors ([\d.eE+-]+) s, UPGMA ([\d.eE+-]+) s, completion ([\d.eE+-]+) s, candidate insertion ([\d.eE+-]+) s", log)
    if stages:
        row.update(zip(("disco_seconds", "similarity_seconds", "anchor_seconds", "upgma_seconds", "completion_seconds", "candidate_insertion_seconds"), map(float, stages.groups())))
    observation = re.search(r"Original observation preparation: ([\d.eE+-]+) s", log)
    if observation:
        row["observation_seconds"] = float(observation[1])
    return row


def report(work):
    rows = []
    for rep in ("R1", "R2"):
        for name, label, _, _ in METHODS:
            path = work / rep / name / "row.json"
            if path.exists():
                row = json.loads(path.read_text())
                if row["exit_code"] == 0:
                    row = enrich(row)
                row["label"] = label
                rows.append(row)
    bench.save(work / "results.json", rows)
    fields = ["replicate", "method", "candidate_clusters", "total_splits", "final_scored_splits", "rf_percent", "wall_seconds", "candidate_seconds", "weight_seconds_total", "peak_ram_mib", "gpu_peak_sampled_mib", "disco_components", "duplication_cuts", "discarded_components", "already_complete", "inserted_leaves", "excluded_insertions", "disco_new_sets", "upgma_new_sets", "inherited_additions_passes", "speciation_exclusions", "top_insertions", "observation_seconds", "disco_seconds", "similarity_seconds", "anchor_seconds", "upgma_seconds", "completion_seconds", "candidate_insertion_seconds", "final_score", "exit_code", "log", "tree"]
    with (work / "results.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fields)
        writer.writeheader()
        writer.writerows({key: row.get(key) for key in fields} for row in rows)
    lines = ["# Current C++ S2: strict, duplication scope, top-down and exhaustive", "",
        "Dataset: taxa2000_gt1000_dup1_loss0.1_pop45800000, R1 and R2. Each input has 1,000 gene families and 2,001 species labels including the simulator outgroup. All runs are freshly rebuilt C++ at a73ce82 (functional source a314438), I2, strict CUDA, 28 CPU threads, default seeds, cross-tree splits off. One sequential run per configuration; timings are not medians. Compilation, RF and GPU sampling are outside the executable's reported time; GNU wall time includes all inference preprocessing/rooting/tagging/parsing. No algorithm changes were made for this experiment.", "",
        "| Rep | S2 configuration | Candidate clades | All DP splits | Scored splits | RF | Wall s | Candidate prep s | CUDA weights s | Peak RAM MiB | Sampled VRAM MiB |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    good = [row for row in rows if row["exit_code"] == 0]
    for row in good:
        lines.append(f"| {row['replicate']} | {row['label']} | {row['candidate_clusters']:,} | {row['total_splits']:,} | {row['final_scored_splits']:,} | {row['rf_percent']:.3f}% | {row['wall_seconds']:.2f} | {row['candidate_seconds']:.2f} | {row['weight_seconds_total']:.2f} | {row['peak_ram_mib']:.1f} | {row['gpu_peak_sampled_mib']} |")
    lines += ["", "Candidate clades = eligible unique non-root clades reported by stats.json (singleton clades are included when admitted). All DP splits = deduplicated rooted child-pair transitions, not the n-3 branches of the output tree. Scored splits = the root-reachable subset sent to the weight calculation. These are three different counts. GPU memory is process-attributed nvidia-smi sampling at 0.25 s intervals, a lower bound on the true peak. RAM is whole-process GNU-time peak RSS, not device memory.", "",
        "## Completion and source counts", "",
        "| Rep | Configuration | Retained DISCO components | Already complete | Leaves inserted | Outside-scope insertions avoided | New DISCO set records | New UPGMA set records |",
        "|---|---|---:|---:|---:|---:|---:|---:|"]
    for row in good:
        lines.append(f"| {row['replicate']} | {row['label']} | {row.get('disco_components', 0):,} | {row.get('already_complete', 0):,} | {row.get('inserted_leaves', 0):,} | {row.get('excluded_insertions', 0):,} | {row.get('disco_new_sets', 0):,} | {row.get('upgma_new_sets', 0):,} |")
    lines += ["", "Source additions in the log count newly interned set records, which need not all be eligible candidate clades. They are not interchangeable with the candidate-clade column. Exhaustive starts with S1 candidates already present, so its DISCO additions are incremental after S1.", "",
        "## Interpretation and implementation caveats", "",
        "- Default: existing strict lineage scope, no S1 candidates. Duplication scope: detached components may restore species seen in either child of their original duplication, no inherited inferred scope.",
        "- Top-down: existing temporary top-down algorithm, not guide-bounded. It uses observed duplication scope plus eligible inserted taxa inherited down the surviving arm, preserving original speciation exclusions. Its residual top component targets the global species set.",
        "- Exhaustive: production S2 with --exhaustive; includes S1 candidates and completes every retained DISCO component globally. Cross-tree transitions remain off.",
        "- All three executables use current shared scoring, preprocessing and similarity sources. However, top-down still retains ordinary DISCO trees and uses serial per-tree candidate extraction; default/duplication use compact components and parallel batch extraction. Duplication's existing wrapper also retains original gene graphs longer than default. Therefore runtime/RAM differences reflect these existing implementation differences as well as scope. This benchmark deliberately did not redesign the temporary algorithms.", "",
        "## Exact objective scores", "", "| Rep | Configuration | Final triplet score |", "|---|---|---:|"]
    for row in good:
        lines.append(f"| {row['replicate']} | {row['label']} | {row['final_score']} |")
    lines += ["", "Full machine-readable results: [results.csv](results.csv), [results.json](results.json). Executable/input hashes and commands: [manifest.json](manifest.json); archived executables are in binaries/. Per-run folders contain terminal.log, resource.txt, command.json, GPU samples, species.tree and stats.json. current.json records progress. Verification before runs: shared CPU/CUDA suites plus scope fixtures; see the accompanying validation record."]
    (work / "SUMMARY.md").write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=28)
    parser.add_argument("--timeout", type=float, default=10800)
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
    for _, _, relative, _ in METHODS:
        if relative in binaries:
            continue
        source = bench.ROOT / relative
        target = archive / source.name
        if target.exists() and bench.digest(target) != bench.digest(source):
            raise RuntimeError(f"Archived binary differs: {target}; use a new output directory")
        if not target.exists():
            shutil.copy2(source, target)
        binaries[relative] = dict(path=str(target), sha256=bench.digest(target))
    base = bench.ROOT.parent / "data/taxa2000_gt1000_dup1_loss0.1_pop45800000"
    cases = []
    for rep in ("R1", "R2"):
        source = base / rep / "stelar-pro/all_gt_stripped.trees"
        truth = base / rep / "species-tree/s_tree.trees"
        cases.append(dict(dataset="taxa2000_gt1000_dup1_loss0.1_pop45800000", replicate=rep,
                          input=str(source), truth=str(truth), output=str(args.work / rep),
                          input_sha256=bench.digest(source), truth_sha256=bench.digest(truth)))
    bench.save(args.work / "manifest.json", dict(cases=cases, binaries=binaries,
        source_head=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=bench.ROOT, text=True).strip(),
        git_diff=subprocess.check_output(["git", "diff", "--stat"], cwd=bench.ROOT, text=True),
        methods=[dict(name=name, label=label, executable=relative, flags=flags) for name,label,relative,flags in METHODS],
        threads=args.threads, intersection=args.intersection, cross_tree=False,
        gpu=subprocess.check_output(["nvidia-smi", "--query-gpu=name,driver_version,memory.total", "--format=csv,noheader"], text=True).strip()))
    for case in cases:
        for name, _, relative, flags in METHODS:
            args.native = Path(binaries[relative]["path"])
            args.extra_flags = flags
            row = bench.run_one(case, (name, "cpp", "s2"), args,
                dict(cpp_binary_sha256=binaries[relative]["sha256"], native_backend_sha256="native-cpp"))
            report(args.work)
            if row["exit_code"]:
                raise RuntimeError(f"Run failed: {row['log']}")
    bench.save(args.work / "current.json", dict(status="complete", runs=8))


if __name__ == "__main__":
    main()
