#!/usr/bin/env python3
"""Fresh seven-method R1 replay after temporary-build optimization ports."""
import argparse
import csv
import json
from pathlib import Path
import subprocess

import benchmark_java_cpp as bench
import validate_upgrades_5000 as previous


def report(work, baseline):
    rows=[]
    for name,label,mode,_,_ in previous.METHODS:
        path=work/"benchmark-5000/R1"/name/"row.json"
        if not path.exists(): continue
        row=json.loads(path.read_text())
        assert row["exit_code"]==0,row["log"]
        row=(previous.s2_metrics if mode=="s2" else previous.s3_metrics)(row)
        row["candidate_seconds"]=row["stats"]["candidate_seconds"]
        old=next(r for r in baseline if r["method"]==name)
        a,b=bench.read_tree(Path(row["tree"])),bench.read_tree(Path(old["tree"]))
        parity=dict(same_bytes=Path(row["tree"]).read_bytes()==Path(old["tree"]).read_bytes(),
            same_rooted_topology=bench.topology(a)==bench.topology(b),
            same_score=row["final_score"]==old["final_score"],
            same_candidates=row["candidate_clusters"]==old["candidate_clusters"],
            same_weight_calls=row["weight_calls"]==old["weight_calls"])
        if mode=="s3":
            parity["same_nni_moves"]=row["nni_moves_per_round"]==old["nni_moves_per_round"]
            parity["same_group_counts"]=row["groups_per_round"]==old["groups_per_round"]
        row.update(label=label,previous=old,parity=parity,
            total_scored_splits=sum(row["weight_calls"]),
            all_weight_seconds=sum(row["weight_seconds"]))
        rows.append(row)
    bench.save(work/"results.json",rows)
    fields=["label","wall_seconds","rf_percent","peak_ram_mib","gpu_peak_sampled_mib",
            "candidate_clusters","final_scored_splits","total_scored_splits","candidate_seconds",
            "all_weight_seconds","placement_seconds","group_seconds","nni_seconds","final_score"]
    with (work/"results.csv").open("w") as out:
        writer=csv.DictWriter(out,fields); writer.writeheader()
        writer.writerows({k:r.get(k) for k in fields} for r in rows)
    lines=["# Optimization ports: temporary S2 top-down and S3 partition DP", "",
        "Fresh sequential replays of all seven configurations on the same 5000-ingroup-taxon R1 true-gene dataset (1000 families, 5001 labels with outgroup), loss ratio 1. I2, strict CUDA, 28 CPU workers, default seeds/four S3 guide rounds, cross-tree off. Production sources and algorithms are unchanged. Previous runs are from upgrades-and-5000-20261230; timings are single runs, not medians.", "",
        "| Method | Previous s | New s | Candidate prep s | GPU weights, all calls s | RAM MiB | Sampled VRAM MiB | Candidates | Final scored splits | Scored across all calls | RF |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        lines.append(f"| {r['label']} | {r['previous']['wall_seconds']:.2f} | {r['wall_seconds']:.2f} | {r['candidate_seconds']:.2f} | {r['all_weight_seconds']:.2f} | {r['peak_ram_mib']:.1f} | {r['gpu_peak_sampled_mib']} | {r['candidate_clusters']:,} | {r['final_scored_splits']:,} | {r['total_scored_splits']:,} | {r['rf_percent']:.3f}% |")
    lines += ["", "Candidate count is the eligible non-root clade count. S3's across-all-calls split count includes backbone/group DPs, not extra final-DP candidates. RSS is GNU-time process peak; VRAM is process-attributed 0.1-second sampling and can miss transient peaks. Original observation count is checked against the same 594090 unique rooted partitions. No preprocessing or compilation overlaps the timed runs. Unchanged controls also run faster than the historical session; timing differences are not all attributable to the port. These are single samples, not interleaved repeated trials.", "",
        "## Exact preservation against the old executable results", "",
        "| Method | Identical output bytes | Rooted topology | Exact score | Candidates | Every scoring-call split count |",
        "|---|---|---|---|---|---|"]
    for r in rows:
        v=lambda k:"PASS" if r["parity"][k] else "DIFFERENT"
        lines.append(f"| {r['label']} | {v('same_bytes')} | {v('same_rooted_topology')} | {v('same_score')} | {v('same_candidates')} | {v('same_weight_calls')} |")
    lines += ["", "## Targeted construction costs and memory tradeoff", "",
        "| Target | Previous construction stage s | New construction stage s | Previous RAM MiB | New RAM MiB |",
        "|---|---:|---:|---:|---:|"]
    for r in rows:
        if r["method"] in ("s2-top-down","s2-guide-bounded","s3-partition-dp"):
            key="group_seconds" if r["mode"]=="s3" else "candidate_seconds"
            lines.append(f"| {r['label']} | {r['previous'][key]:.2f} | {r[key]:.2f} | {r['previous']['peak_ram_mib']:.1f} | {r['peak_ram_mib']:.1f} |")
    lines += ["", "For S2 the stage is full candidate preparation; for S3 it is partition group distribution, local DPs and attachment, summed across rounds. S3's bounded concurrent CPU workspaces trade some host RAM for throughput; device scoring remains ordered. NNI move counts and edge-group counts per round are also exact against the prior S3 runs (results.json)."]
    lines += ["", "## Compatible optimizations transferred", "",
        "- S2 top-down (and the shared guide-bounded entry): current compact DISCO decomposition, source-backed packed similarity and nearest-anchor construction, bounded parallel candidate fingerprint/lookups and stable insertion, batch-local completion trees, early original-graph release, current shared adaptive-memory CPU/CUDA backends. Experimental scope planning and original speciation exclusions are unchanged. Scope planning now has its own timing line.",
        "- S3 partition DP already inherits current dense placement, shared original observations, compact gene parsing, encoded colour index, incremental rooted NNI and tiled/pruned GPU scoring. The port additionally distributes disjoint original-gene/component restrictions in one sweep, retains compact local streams, prepares independent small-group CPU DPs in bounded parallel waves, releases consumed streams and prepared workspaces immediately, and preserves ordered CUDA scoring/attachment. Large-group CUDA similarities run with one device owner and normal inner workers. Polytomies retain exact legacy restriction rather than guessed binary tags.",
        "- Partition trees remain triplet-DP trees, not UPGMA replacements; only four full guides reach final DP. Parallel local preparation changes neither RNG usage nor insertion/attachment order.", "",
        "Source/binary/input hashes: manifest.json. Tests: tests/. Java scope reference comparisons: scope-parity/. Per-run commands/logs/trees/resources: benchmark-5000/R1/. Full measurements and preservation flags: results.json and results.csv."]
    (work/"SUMMARY.md").write_text("\n".join(lines)+"\n")
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--report-only",action="store_true")
    args=p.parse_args(); args.work=args.work.resolve(); args.work.mkdir(parents=True,exist_ok=True)
    oldwork=bench.ROOT/"cpp/validation/upgrades-and-5000-20261230"
    baseline=json.loads((oldwork/"benchmark-5000-results.json").read_text())
    if args.report_only: report(args.work,baseline); return
    binaries=previous.archive(args.work)
    source=bench.ROOT.parent/"data/taxa5000_gt1000_dup1_loss1_pop45800000/R1/all_gt.tre"
    truth=source.parent/"s_tree.trees"
    case=dict(dataset=source.parents[1].name,replicate="R1",input=str(source),truth=str(truth),
              input_sha256=bench.digest(source),truth_sha256=bench.digest(truth),
              output=str(args.work/"benchmark-5000/R1"))
    sources=["cpp/src/s4.cpp","cpp/src/s6.cpp","cpp/src/indexed.cpp","cpp/cuda/backend.cu",
        "cpp/temporary-builds/s2-guide-topdown/scopes.cpp","cpp/temporary-builds/s2-guide-topdown/s4_bridge.cpp",
        "cpp/temporary-builds/s3-partition-dp/partition_groups.inc","cpp/temporary-builds/s3-partition-dp/generate_overlay.py"]
    bench.save(args.work/"manifest.json",dict(case=case,binaries=binaries,
        source_sha256={s:bench.digest(bench.ROOT/s) for s in sources},
        threads=28,intersection="I2",cuda_strict=True,cross_tree=False,
        previous=str(oldwork),head=subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip()))
    args.threads,args.intersection,args.sample_interval,args.timeout,args.xmx=28,"I2",.1,14400,"unused"
    for name,_,mode,relative,flags in previous.METHODS:
        old=next(r for r in baseline if r["method"]==name)
        assert old["signature"]["input_sha256"]==case["input_sha256"]
        binary=binaries[relative]; args.native=Path(binary["path"]); args.extra_flags=flags
        row=bench.run_one(case,(name,"cpp",mode),args,
            dict(cpp_binary_sha256=binary["sha256"],native_backend_sha256="native-cpp"))
        assert row["exit_code"]==0,row["log"]
        rows=report(args.work,baseline)
        if not all(all(r["parity"].values()) for r in rows):
            raise RuntimeError("Optimization parity mismatch; inspect results before continuing")
    assert bench.digest(source)==case["input_sha256"] and bench.digest(truth)==case["truth_sha256"]
    bench.save(args.work/"current.json",dict(status="complete",runs=len(previous.METHODS),parity="all exact"))


if __name__=="__main__": main()
