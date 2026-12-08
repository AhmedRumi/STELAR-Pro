#!/usr/bin/env python3
"""Sequential, resumable S3 placement benchmarks against frozen executables.

Example (run before and after separately, never concurrently):
  python3 cpp/test/benchmark_s3_placement.py --stage before --compute cpu --large
  python3 cpp/test/benchmark_s3_placement.py --stage after --compute cpu --large

The default run folders are beside the datasets, under the new experiment tag.
--output-dir overrides the summary/work folder; --runs-dir can independently
place all run folders below a chosen directory. CPU runs do not poll NVIDIA.
Saved December 1 GPU results are historical correctness controls, not fresh CPU
timing controls. Compilation, input assembly and RF/parity checks are untimed.
"""
from __future__ import annotations

import argparse
import csv
from dataclasses import asdict
from datetime import datetime
import fcntl
import json
import os
from pathlib import Path
import re
import signal
import statistics
import subprocess
import time

import benchmark_java_cpp as bench


TAG = "stelar-cpp-s3-placement-dp-20261208"
EXPERIMENT = bench.ROOT / "cpp/validation/s3-placement-dp-20261208"
CHECKS = ("rooted_topology", "exact_score", "all_weight_calls", "candidates", "rf")


def run_folder(case, args, compute, stage):
    base = (args.runs_dir / case["dataset"] / case["replicate"]
            if args.runs_dir else Path(case["output"]))
    return base / f"{compute}-{stage}"


def placements(log):
    values = [float(value) for value in re.findall(
        r"S3 fixed-backbone placements:\s*([0-9.eE+-]+)\s*s", log)]
    return dict(placement_seconds=sum(values), placement_round_seconds=values)


def other_inference():
    # Include renamed frozen executables as well as normal production names.
    found = {item["pid"]: item for item in bench.foreign_inference()}
    for folder in Path("/proc").iterdir():
        if not folder.name.isdigit():
            continue
        try:
            executable = Path((folder / "cmdline").read_bytes().split(b"\0", 1)[0].decode()).name
            if executable.startswith("stelar") or executable.startswith("astral-pro"):
                state = (folder / "stat").read_text().split(") ", 1)[1]
                if not state.startswith("Z"):
                    pid = int(folder.name)
                    found[pid] = dict(pid=pid, comm=executable)
        except (OSError, UnicodeError):
            pass
    return list(found.values())


def stop(process):
    if process.poll() is None:
        os.killpg(process.pid, signal.SIGTERM)
        try:
            process.wait(timeout=5)
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()


def run_one(case, args, native, native_digest):
    folder = run_folder(case, args, args.compute, args.stage)
    folder.mkdir(parents=True, exist_ok=True)
    tree, logfile = folder / "species.tree", folder / "terminal.log"
    command = [str(native), "--input", case["input"], "--output", str(tree),
               "--search-space", "s3", "--intersection", args.intersection,
               "--threads", str(args.threads),
               "--cpu" if args.compute == "cpu" else "--gpu-strict"]
    signature = dict(command=command, input_sha256=case["input_sha256"],
                     truth_sha256=case["truth_sha256"], engine_sha256=native_digest)
    rowfile = folder / "row.json"
    if rowfile.exists() and tree.exists():
        saved = json.loads(rowfile.read_text())
        if saved.get("signature") == signature and saved.get("exit_code") == 0:
            print("REUSE", case["dataset"], case["replicate"], args.compute, args.stage, flush=True)
            return saved
    others = other_inference()
    if others:
        raise RuntimeError(f"Refusing overlapping inference: {others}")
    resource = folder / "resource.txt"
    timed = ["/usr/bin/time", "-f", bench.TIME_FORMAT, "-o", str(resource), *command]
    bench.save(folder / "command.json", timed)
    current = dict(dataset=case["dataset"], replicate=case["replicate"],
                   compute=args.compute, stage=args.stage, log=str(logfile),
                   started=datetime.now().isoformat(), status="running")
    print("START", case["dataset"], case["replicate"], args.compute, args.stage,
          str(logfile), flush=True)
    started = time.monotonic()
    peak_gpu, gpu_samples, timed_out = None, 0, False
    with logfile.open("w") as stream:
        process = subprocess.Popen(timed, cwd=bench.ROOT, stdout=stream,
                                   stderr=subprocess.STDOUT, start_new_session=True)
        bench.save(args.output_dir / "current.json", dict(current, wrapper_pid=process.pid))
        gpu_file = (folder / "gpu_samples.csv").open("w") if args.compute == "gpu" else None
        try:
            gpu_writer = csv.writer(gpu_file) if gpu_file else None
            if gpu_writer:
                gpu_writer.writerow(["elapsed_seconds", "process_tree_gpu_mib"])
            while process.poll() is None:
                elapsed = time.monotonic() - started
                if elapsed > args.timeout:
                    timed_out = True
                    stop(process)
                    break
                if gpu_writer:
                    sample = bench.gpu_sample(bench.descendants(process.pid))
                    if sample is not None:
                        gpu_samples += 1
                        peak_gpu = max(peak_gpu or 0, sample)
                        gpu_writer.writerow([f"{elapsed:.4f}", sample])
                        gpu_file.flush()
                time.sleep(.25)
        except BaseException:
            stop(process)
            raise
        finally:
            if gpu_file:
                gpu_file.close()
        code = 124 if timed_out else process.wait()
    result = dict(dataset=case["dataset"], replicate=case["replicate"],
                  method=f"s3-{args.compute}-{args.stage}", compute=args.compute,
                  stage=args.stage, historical=False, signature=signature,
                  tree=str(tree), log=str(logfile), gpu_peak_sampled_mib=peak_gpu,
                  gpu_samples=gpu_samples, **bench.parse_metrics(resource))
    result["exit_code"] = code
    if code == 0:
        try:
            log = logfile.read_text()
            stats = json.loads(Path(str(tree) + ".stats.json").read_text())
            result.update(rf=asdict(bench.compare_newicks(bench.read_tree(tree),
                                                        bench.read_tree(Path(case["truth"])))),
                          final_score=str(bench.score(log)), candidate_clusters=stats["clusters"],
                          weight_calls=list(map(int, re.findall(
                              r"Weight calculation: (\d+) scored splits", log))),
                          reported_seconds=stats["seconds"], **placements(log))
            result["final_scored_splits"] = result["weight_calls"][-1]
            if not result["placement_round_seconds"]:
                raise ValueError("missing S3 placement phase timing")
        except (OSError, ValueError, KeyError, IndexError, AssertionError) as error:
            result.update(exit_code=65, analysis_error=str(error))
    bench.save(rowfile, result)
    bench.save(args.output_dir / "current.json", dict(current, status="finished",
                                                      exit_code=result["exit_code"]))
    print("DONE", case["dataset"], case["replicate"], args.compute, args.stage,
          json.dumps({key: result.get(key) for key in
                      ("exit_code", "wall_seconds", "placement_seconds", "peak_rss_kib")}), flush=True)
    return result


def historical(case):
    if case["dataset"] == "sim200_dup1_loss1":
        folder = (bench.ROOT.parent / "data/sim200_500/sim200_dup1_loss1" /
                  "stelar-cpp-s3-optimized-20261201" / case["replicate"] / "cpp-s3-optimized")
    else:
        folder = (bench.ROOT.parent / "data/taxa2000_gt1000_dup1_loss0.1_pop45800000/R1" /
                  "stelar-pro/stelar-cpp-s3-optimized-20261201/cpp-s3-optimized")
    source = folder / "row.json"
    if not source.exists():
        return None
    row = json.loads(source.read_text())
    if row.get("exit_code") != 0:
        return None
    for key in ("input_sha256", "truth_sha256"):
        if row["signature"][key] != case[key]:
            raise ValueError(f"Historical {key} mismatch: {source}")
    return dict(row, method="s3-gpu-historical-20261201", compute="gpu",
                stage="historical", historical=True, source=str(source),
                **placements(Path(row["log"]).read_text()))


def compare(left, right):
    return dict(dataset=left["dataset"], replicate=left["replicate"],
                left=left["method"], right=right["method"],
                rooted_topology=bench.topology(bench.read_tree(Path(left["tree"]))) ==
                                bench.topology(bench.read_tree(Path(right["tree"]))),
                exact_score=left["final_score"] == right["final_score"],
                all_weight_calls=left["weight_calls"] == right["weight_calls"],
                candidates=left["candidate_clusters"] == right["candidate_clusters"],
                rf=left["rf"] == right["rf"])


def report(cases, args):
    rows, parity = [], []
    for case in cases:
        paired = {}
        reference = historical(case)
        if reference:
            rows.append(reference)
        for compute in ("cpu", "gpu"):
            for stage in ("before", "after"):
                source = run_folder(case, args, compute, stage) / "row.json"
                if not source.exists():
                    continue
                row = json.loads(source.read_text())
                rows.append(row)
                if row["exit_code"] == 0:
                    paired[compute, stage] = row
                    if reference:
                        parity.append(compare(reference, row))
            if (compute, "before") in paired and (compute, "after") in paired:
                parity.append(compare(paired[compute, "before"], paired[compute, "after"]))
    bench.save(args.output_dir / "results.json", rows)
    bench.save(args.output_dir / "parity.json", parity)
    fields = ["dataset", "replicate", "method", "historical", "compute", "stage",
              "raw_rf", "max_rf", "rf_rate", "wall_seconds", "placement_seconds",
              "peak_rss_mib", "gpu_peak_sampled_mib", "candidate_clusters",
              "final_scored_splits", "weight_calls", "final_score", "exit_code", "log"]
    with (args.output_dir / "results.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            values = {key: row.get(key) for key in fields}
            values.update({key: row.get("rf", {}).get(key)
                           for key in ("raw_rf", "max_rf", "rf_rate")})
            values["peak_rss_mib"] = row.get("peak_rss_kib", 0) / 1024
            writer.writerow(values)
    lines = ["# C++ S3 placement scoring comparison", "",
             "Fresh before/after runs use the indicated compute backend, I2 unless explicitly changed, "
             "and one inference at a time. GNU-time wall/RSS include preprocessing, rooting/tagging "
             "and inference. Compilation, input preparation and RF/parity checks are excluded. "
             "Placement seconds sum all fixed-backbone placement phases. GPU memory is sampled, "
             "process-attributed memory; CPU runs perform no GPU polling.", "",
             "The December 1 strict-GPU rows are historical controls. Compare their output parity "
             "with either backend; compare speed using fresh before/after rows on the same backend.", "",
             "| Dataset | Build/backend | Runs | RF | Wall s | Placement s | Peak RSS MiB | GPU MiB | Final splits |",
             "|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    methods = list(dict.fromkeys(row["method"] for row in rows))
    for dataset in dict.fromkeys(case["dataset"] for case in cases):
        for method in methods:
            group = [row for row in rows if row["dataset"] == dataset and
                     row["method"] == method and row["exit_code"] == 0]
            if not group:
                continue
            mean = lambda key: statistics.fmean(row[key] for row in group)
            gpu = [row["gpu_peak_sampled_mib"] for row in group
                   if row.get("gpu_peak_sampled_mib") is not None]
            gpu_text = f"{statistics.fmean(gpu):.1f}" if gpu else "—"
            label = "historical GPU, Dec 1" if group[0]["historical"] else method
            lines.append(f"| {dataset} | {label} | {len(group)} | "
                         f"{statistics.fmean(row['rf']['rf_rate'] for row in group):.4%} | "
                         f"{mean('wall_seconds'):.2f} | {mean('placement_seconds'):.6f} | "
                         f"{mean('peak_rss_kib') / 1024:.1f} | {gpu_text} | "
                         f"{mean('final_scored_splits'):.1f} |")
    failed = [item for item in parity if not all(item[key] for key in CHECKS)]
    run_failures = [row for row in rows if row["exit_code"]]
    lines += ["", f"Exact parity: {len(parity) - len(failed)}/{len(parity)} comparisons pass "
              "(rooted topology, final score, every weight-call split count, candidates and RF).",
              f"Failed inference/metric records: {len(run_failures)}.", "",
              "Per-run commands, trees, logs, phase timings and GNU-time reports are retained. "
              "results.csv lists every replicate; parity.json contains every exact check."]
    (args.output_dir / "SUMMARY.md").write_text("\n".join(lines) + "\n")
    return dict(comparisons=len(parity), mismatches=len(failed), run_failures=len(run_failures))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("before", "after"), required=True)
    parser.add_argument("--compute", choices=("cpu", "gpu"), default="cpu")
    parser.add_argument("--replicates", type=int, choices=range(0, 11), default=10)
    parser.add_argument("--large", action="store_true", help="Also include 2000-taxon R1")
    parser.add_argument("--threads", type=int, default=28)
    parser.add_argument("--intersection", choices=("I1", "I2"), default="I2")
    parser.add_argument("--native", type=Path, help="Override selected frozen/current executable")
    parser.add_argument("--timeout", type=float, default=7200)
    parser.add_argument("--output-dir", type=Path, default=EXPERIMENT / "benchmark")
    parser.add_argument("--runs-dir", type=Path, help="Override data-local per-run output roots")
    parser.add_argument("--report-only", action="store_true", help="Refresh saved reports without inference")
    args = parser.parse_args()
    if args.threads < 1 or args.timeout <= 0:
        parser.error("threads and timeout must be positive")
    args.output_dir = args.output_dir.resolve()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    if args.runs_dir:
        args.runs_dir = args.runs_dir.resolve()
    name = "stelar-pro-cpp-cpu" if args.compute == "cpu" else "stelar-pro-cpp"
    native = (args.native or (EXPERIMENT / "before/bin" / name if args.stage == "before"
                             else bench.ROOT / "cpp/bin" / name)).resolve()
    cases = [case for case in bench.datasets(TAG) if
             (case["dataset"] == "sim200_dup1_loss1" and
              int(case["replicate"]) <= args.replicates) or
             (args.large and case["dataset"] == "taxa2000_R1")]
    if not cases:
        parser.error("no datasets selected")
    # A shared advisory lock also prevents two benchmark launchers racing before
    # their inference child processes become visible in /proc.
    EXPERIMENT.mkdir(parents=True, exist_ok=True)
    with (EXPERIMENT / ".benchmark.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            parser.error("another S3 placement benchmark is active")
        if not args.report_only:
            digest = bench.digest(native)
            bench.save(args.output_dir / f"manifest-{args.compute}-{args.stage}.json",
                       dict(native=str(native), sha256=digest, compute=args.compute,
                            stage=args.stage, threads=args.threads,
                            intersection=args.intersection, cases=cases))
            for case in cases:
                row = run_one(case, args, native, digest)
                report(cases, args)
                if row["exit_code"]:
                    return row["exit_code"]
        checks = report(cases, args)
        status = "failed" if checks["mismatches"] or checks["run_failures"] else "complete"
        bench.save(args.output_dir / "current.json", dict(status=status, **checks))
        print(json.dumps(dict(status=status, **checks)), flush=True)
        print(args.output_dir / "SUMMARY.md", flush=True)
        return int(status != "complete")


if __name__ == "__main__":
    raise SystemExit(main())
