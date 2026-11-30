#!/usr/bin/env python3
"""Benchmark only the three isolated experiments, reusing matched native controls."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import statistics
import sys
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "cpp/test"))
import benchmark_java_cpp as benchmark

METHODS = (
    ("cpp-s2", "C++ s2 strict", None, "s2"),
    ("cpp-s3", "C++ s3", None, "s3"),
    ("cpp-s2-guide-bounded", "C++ s2 guide-bounded", "s2-guide-topdown/bin/stelar-pro-cpp-s2-guide-bounded", "s2"),
    ("cpp-s2-top-down", "C++ s2 top-down", "s2-guide-topdown/bin/stelar-pro-cpp-s2-top-down", "s2"),
    ("cpp-s3-partition-dp", "C++ s3 partition DP", "s3-partition-dp/bin/stelar-pro-cpp-s3-partition-dp", "s3"),
)


def production_hashes():
    paths = []
    for folder in (ROOT / "src", ROOT / "cpp/src", ROOT / "cpp/include", ROOT / "cpp/cuda"):
        paths.extend(path for path in folder.rglob("*") if path.is_file())
    paths += [ROOT / "cpp/Makefile", ROOT / "cpp/CMakeLists.txt",
              ROOT / "cpp/bin/stelar-pro-cpp", ROOT / "cpp/bin/stelar-pro-cpp-cpu"]
    return {str(path.relative_to(ROOT)): benchmark.digest(path) for path in sorted(paths)}


def load_controls():
    source = ROOT / "cpp/validation/paired-s2-s3-20261127"
    manifest = json.loads((source / "manifest.json").read_text())
    saved = json.loads((source / "results.json").read_text())
    cases = [case for case in manifest["cases"] if case["dataset"] == "sim200_dup1_loss1"]
    assert len(cases) == 10 and {case["replicate"] for case in cases} == {f"{i:02d}" for i in range(1, 11)}
    assert manifest["threads"] == 28
    assert benchmark.digest(ROOT / "cpp/bin/stelar-pro-cpp") == manifest["cpp_binary_sha256"]
    controls = []
    for case in cases:
        assert benchmark.digest(Path(case["input"])) == case["input_sha256"]
        assert benchmark.digest(Path(case["truth"])) == case["truth_sha256"]
        for method in ("cpp-s2", "cpp-s3"):
            row = next(row for row in saved if row["dataset"] == case["dataset"]
                       and row["replicate"] == case["replicate"] and row["method"] == method)
            assert row["exit_code"] == 0 and Path(row["tree"]).is_file()
            for key in ("input_sha256", "truth_sha256"):
                assert row["signature"][key] == case[key]
            assert row["signature"]["engine_sha256"] == manifest["cpp_binary_sha256"]
            command = row["signature"]["command"]
            assert "--gpu-strict" in command
            assert command[command.index("--threads") + 1] == "28"
            # Independently check the stored RF and score against the saved tree/log.
            rf = benchmark.compare_newicks(benchmark.read_tree(Path(row["tree"])),
                                           benchmark.read_tree(Path(case["truth"])))
            assert rf.raw_rf == row["rf"]["raw_rf"]
            assert str(benchmark.score(Path(row["log"]).read_text())) == row["final_score"]
            row = dict(row, reused=True, reference=str(source / "results.json"))
            controls.append(row)
    return cases, controls


def report(work, rows):
    benchmark.save(work / "results.json", rows)
    fields = ["replicate", "method", "reused", "raw_rf", "max_rf", "rf_rate", "wall_seconds",
              "peak_rss_mib", "gpu_peak_sampled_mib", "candidate_clusters", "final_scored_splits",
              "all_weight_call_splits", "weight_calls", "weight_seconds", "final_score", "log"]
    with (work / "results.csv").open("w") as out:
        writer = csv.DictWriter(out, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            values = {key: row.get(key) for key in fields}
            values.update({key: row.get("rf", {}).get(key) for key in ("raw_rf", "max_rf", "rf_rate")})
            values.update(peak_rss_mib=row.get("peak_rss_kib", 0) / 1024,
                          all_weight_call_splits=sum(row.get("weight_calls", [])),
                          weight_calls=len(row.get("weight_calls", [])),
                          weight_seconds=sum(row.get("weight_seconds", [])))
            writer.writerow(values)
    lines = ["# C++ completion-scope and partition-DP experiments", "",
             "Estimated sim200_dup1_loss1 trees, replicates 01–10: 1,000 gene families and 201 species labels including outgroup.", "",
             "Production s2/s3 rows reuse the verified November 27 native runs; the three experimental rows are new November 30 runs. "
             "All use the same species-mapped inputs, default seed/four S3 rounds, 28 CPU workers and strict CUDA on this host. "
             "New inference processes run sequentially. GNU-time wall/RSS include preprocessing, rooting/tagging and inference; "
             "compilation, validation, input normalization and RF checks are excluded. GPU RAM is a process-attributed sampled peak (lower bound). "
             "Dates differ between controls and new runs, so timing differences are single-run observations, not contemporaneous paired speed estimates.", "",
             "| Method | Completed | Mean RF | Mean wall, s | Mean peak RAM, MiB | Mean GPU RAM, MiB | Mean final scored splits | Mean scored splits across all calls |",
             "|---|---:|---:|---:|---:|---:|---:|---:|"]
    summaries = []
    for key, label, _, _ in METHODS:
        group = [row for row in rows if row["method"] == key and row["exit_code"] == 0]
        if not group:
            continue
        mean = lambda fn: statistics.fmean(fn(row) for row in group)
        summary = dict(method=key, count=len(group), rf_rate=mean(lambda r: r["rf"]["rf_rate"]),
                       wall_seconds=mean(lambda r: r["wall_seconds"]),
                       peak_rss_mib=mean(lambda r: r["peak_rss_kib"] / 1024),
                       gpu_peak_sampled_mib=mean(lambda r: r["gpu_peak_sampled_mib"]),
                       final_scored_splits=mean(lambda r: r["final_scored_splits"]),
                       all_weight_call_splits=mean(lambda r: sum(r["weight_calls"])))
        summaries.append(summary)
        lines.append(f"| {label} | {len(group)}/10 | {summary['rf_rate']:.4%} | {summary['wall_seconds']:.2f} | "
                     f"{summary['peak_rss_mib']:.1f} | {summary['gpu_peak_sampled_mib']:.1f} | "
                     f"{summary['final_scored_splits']:.1f} | {summary['all_weight_call_splits']:.1f} |")
    benchmark.save(work / "means.json", summaries)
    lines += ["", "The final-split column excludes S3's backbone/group calls. The all-calls column sums those calls too; "
              "it is not a globally deduplicated split count.", "",
              "Both experimental s2 scopes retain observed duplication species and block additions from original off-path speciation siblings. "
              "As in their prior S4 definitions, both complete the residual top component globally; strict s2 retains its observed family scope. "
              "Guide-bounded uses each duplication's independently computed bottom-up LCA in the triplet-UPGMA guide. "
              "Top-down routes only newly inserted taxa through original surviving arms, including filtered intermediate components.", "",
              "Experimental s3 keeps its existing backbone, placements, four rounds, NNI and final DP. "
              "Its partition trees use the same restricted original-gene scoring and restricted duplication-scope DISCO candidate recipe as backbones. "
              "Groups of one/two species attach directly; larger groups use local DP. UPGMA still supplies each local guide/scaffold. "
              "Synthetic completion-node admission matches the current backbone path; no unrelated candidate-filter fix is included.", "",
              "## Per-replicate RF", "",
              "| Replicate | s2 strict | s3 | s2 guide-bounded | s2 top-down | s3 partition DP |",
              "|---|---:|---:|---:|---:|---:|"]
    for index in range(1, 11):
        rep = f"{index:02d}"
        values = []
        for method, _, _, _ in METHODS:
            row = next((row for row in rows if row["replicate"] == rep and row["method"] == method), None)
            values.append(f"{row['rf']['rf_rate']:.4%}" if row and row["exit_code"] == 0 else "pending")
        lines.append("| " + " | ".join([rep, *values]) + " |")
    if len(summaries) == len(METHODS) and all(item["count"] == 10 for item in summaries):
        lookup = {(row["replicate"], row["method"]): row for row in rows}
        equal_rf = equal_score = equal_tree = 0
        for index in range(1, 11):
            rep = f"{index:02d}"
            original, changed = lookup[rep, "cpp-s3"], lookup[rep, "cpp-s3-partition-dp"]
            equal_rf += original["rf"]["raw_rf"] == changed["rf"]["raw_rf"]
            equal_score += original["final_score"] == changed["final_score"]
            equal_tree += benchmark.compare_newicks(
                benchmark.read_tree(Path(original["tree"])),
                benchmark.read_tree(Path(changed["tree"]))).raw_rf == 0
        means = {item["method"]: item for item in summaries}
        ratio = means["cpp-s3-partition-dp"]["wall_seconds"] / means["cpp-s3"]["wall_seconds"]
        split_ratio = means["cpp-s3-partition-dp"]["all_weight_call_splits"] / means["cpp-s3"]["all_weight_call_splits"]
        lines += ["", "## Findings", "",
                  "Neither expanded s2 scope improves mean RF over strict s2 on these ten replicates; "
                  "both approximately double the scored splits while mean peak RAM remains similar.", "",
                  f"Partition-DP s3 matches production s3's final objective in {equal_score}/10 replicates "
                  f"and RF in {equal_rf}/10; its unrooted topology matches in {equal_tree}/10. "
                  f"Its observed mean wall time is {ratio:.2f}x and summed scoring work is {split_ratio:.2f}x. "
                  "The alternate replicate-02 tree has the same optimum score and RF to truth. "
                  "These experiments do not support promoting a variant on accuracy/speed grounds for this dataset."]
    lines += ["", "Per-run commands, logs, output trees, GNU-time reports and GPU samples are in each replicate/method folder. "
              "Full objective values, weight calls and provenance are in results.json and results.csv. "
              "Normalized unrooted RF retains the simulator outgroup: raw RF / 396."]
    (work / "SUMMARY.md").write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-controls", action="store_true")
    parser.add_argument("--methods", nargs="*", choices=[item[0] for item in METHODS if item[2]])
    args = parser.parse_args()
    cases, controls = load_controls()
    if args.check_controls:
        print(f"Verified {len(controls)} matched-input native controls; no reruns needed.")
        return 0
    work = ROOT.parent / "data/sim200_500/sim200_dup1_loss1/stelar-cpp-scope-partition-20261130"
    work.mkdir(parents=True, exist_ok=True)
    hashes = production_hashes()
    snapshot = work / "production-before.json"
    if snapshot.exists():
        assert json.loads(snapshot.read_text()) == hashes, "Production files differ from experiment snapshot"
    else:
        benchmark.save(snapshot, hashes)
    selected = [item for item in METHODS if item[2] and (not args.methods or item[0] in args.methods)]
    binaries = {key: ROOT / "cpp/temporary-builds" / relative for key, _, relative, _ in selected}
    for binary in binaries.values():
        assert binary.is_file(), str(binary)
    manifest = dict(dataset="sim200_dup1_loss1", input_cases=cases, threads=28, gpu_strict=True,
                    reused_controls=20, new_methods={key: dict(binary=str(path), sha256=benchmark.digest(path))
                                                    for key, path in binaries.items()})
    benchmark.save(work / "manifest.json", manifest)
    previous = json.loads((work / "results.json").read_text()) if (work / "results.json").exists() else []
    rows = controls + [row for row in previous if row["method"] not in ("cpp-s2", "cpp-s3")]
    report(work, rows)
    for case in cases:
        case = dict(case, output=str(work / case["replicate"]))
        for key, _, _, mode in selected:
            native = binaries[key]
            runtime = SimpleNamespace(native=native, threads=28, work=work, timeout=1800,
                                      sample_interval=.25)
            record = dict(cpp_binary_sha256=benchmark.digest(native), native_backend_sha256={})
            row = benchmark.run_one(case, (key, "cpp", mode), runtime, record)
            row["reused"] = False
            rows = [old for old in rows if (old["replicate"], old["method"]) != (case["replicate"], key)]
            rows.append(row)
            report(work, rows)
            if row["exit_code"]:
                raise RuntimeError(f"{key} replicate {case['replicate']} failed; see {row['log']}")
    assert production_hashes() == hashes, "Production source or executable changed"
    benchmark.save(work / "production-after.json", production_hashes())
    benchmark.save(work / "current.json", dict(status="complete", completed=len(rows), summary=str(work / "SUMMARY.md")))
    print((work / "SUMMARY.md").read_text())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
