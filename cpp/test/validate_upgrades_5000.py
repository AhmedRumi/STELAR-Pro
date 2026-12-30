#!/usr/bin/env python3
"""Saved-result regression and the seven-method new 5K benchmark."""
import argparse
import csv
import json
from pathlib import Path
import re
import shutil
import subprocess

import benchmark_java_cpp as bench
from benchmark_s2_scopes_2000 import enrich as s2_metrics
from benchmark_s3_partition_2000 import enrich as s3_metrics


METHODS = (
    ("s2-strict", "S2 strict", "s2", "cpp/bin/stelar-pro-cpp", ()),
    ("s2-duplication", "S2 duplication scope", "s2", "cpp/temporary-builds/s2-duplication-scope/bin/stelar-pro-cpp-s2-duplication", ()),
    ("s2-guide-bounded", "S2 guide-bounded", "s2", "cpp/temporary-builds/s2-guide-topdown/bin/stelar-pro-cpp-s2-guide-bounded", ()),
    ("s2-top-down", "S2 top-down", "s2", "cpp/temporary-builds/s2-guide-topdown/bin/stelar-pro-cpp-s2-top-down", ()),
    ("s2-exhaustive", "S2 exhaustive", "s2", "cpp/bin/stelar-pro-cpp", ("--exhaustive",)),
    ("s3-default", "S3 default", "s3", "cpp/bin/stelar-pro-cpp", ()),
    ("s3-partition-dp", "S3 partition DP", "s3", "cpp/temporary-builds/s3-partition-dp/bin/stelar-pro-cpp-s3-partition-dp", ()),
)


def load(path):
    return json.loads(path.read_text())


def archive(work):
    folder=work/"binaries";folder.mkdir(parents=True,exist_ok=True)
    binaries={}
    for _,_,_,relative,_ in METHODS:
        if relative in binaries:
            continue
        source=bench.ROOT/relative;target=folder/source.name
        if target.exists() and bench.digest(target)!=bench.digest(source):
            raise RuntimeError(f"Binary changed; use a new work folder: {target}")
        if not target.exists():
            shutil.copy2(source,target)
        binaries[relative]=dict(path=str(target),sha256=bench.digest(target))
    bench.save(work/"build-manifest.json",dict(binaries=binaries,
        head=subprocess.check_output(["git","rev-parse","HEAD"],cwd=bench.ROOT,text=True).strip(),
        threads=28,intersection="I2",gpu_strict=True,cross_tree=False,guide_rounds=4,
        gpu=subprocess.check_output(["nvidia-smi","--query-gpu=name,driver_version,memory.total","--format=csv,noheader"],text=True).strip()))
    return binaries


def saved_regression_cases():
    root=bench.ROOT
    high=load(root.parent/"data/sim200_500/sim200_dup1_loss1/stelar-cpp-i1-i2-20261130/results.json")
    later=load(root/"cpp/validation/s3-restored-nni-32-20261209/benchmark/results.json")
    low=load(root/"cpp/validation/s3-nni16-vram-20261209/results.json")
    no_dup=load(root/"cpp/validation/s2-s3-upgrades-sim500-20261214/results.json")
    rows=[]
    for rep in ("01","02"):
        for mode in ("s2","s3"):
            if mode=="s2":
                r=next(r for r in high if r["replicate"]==rep and r["mode"]==mode)
            else:
                r=next(r for r in later if r["dataset"]=="sim200_dup1_loss1" and r["replicate"]==rep and r["method"]=="s3-gpu-after")
            rows.append(dict(r,dataset="sim200_dup1_loss1",mode=mode,baseline_source="November 30 S2 / December 9 S3 saved outputs"))
    for rep in ("01","02"):
        for mode in ("s2","s3"):
            r=next(r for r in low if r["dataset"]=="sim500_dup1_loss0.1" and r["replicate"]==rep and r["method"]=="after-"+mode)
            rows.append(dict(r,baseline_source="December 9 saved outputs"))
    for mode in ("s2","s3"):
        r=next(r for r in no_dup if r["method"]=="current-"+mode)
        rows.append(dict(r,baseline_source="December 14 saved outputs"))
    return rows


def regression_report(work, results):
    bench.save(work/"regression-results.json",results)
    lines=["# Upgraded S2/S3 versus saved results", "",
        "Ten fresh runs: both modes on five estimated-gene replicates across three model conditions. Saved outputs, not historical executables, are the references; their input/truth SHA256 values are checked before running. Current runs use I2, strict CUDA, 28 CPU workers, default seeds/four S3 rounds and local transitions. Historical timings are not controlled contemporaneous speed comparisons. These cases do not hit the older, higher S3 NNI move cap.", "",
        "| Model | Rep | Mode | Byte-identical tree | Same rooted topology | Exact score | Candidate count | Every weight-call split count | C++ reported total s |",
        "|---|---|---|---|---|---|---|---|---:|"]
    for r in results:
        yes=lambda key: "PASS" if r[key] else "DIFFERENT"
        lines.append(f"| {r['dataset']} | {r['replicate']} | {r['mode']} | {yes('same_bytes')} | {yes('same_topology')} | {yes('same_score')} | {yes('same_candidates')} | {yes('same_weight_calls')} | {r['current']['reported_seconds']:.2f} |")
    lines += ["", "The runtime column uses C++'s steady-clock reported total. GNU wall time is preserved separately in JSON/resources: the sim500 loss0.1 replicate-02 S2 run has wall 1565.91 s versus C++ total 17.42 s and 21.61 s user CPU time. This clock/suspension anomaly is not evidence of an inference slowdown; its external cause was not established. Regression timings are not controlled speed benchmarks, and validation/preparation ran concurrently. References and fresh commands/logs/hashes are in regression-results.json and regression/. A match in ten selected cases is regression evidence, not a proof for all inputs. No production source changes are part of this task."]
    (work/"REGRESSION.md").write_text("\n".join(lines)+"\n")


def regression(args,binaries):
    results=[]
    for old in saved_regression_cases():
        command=old["signature"]["command"]
        source=Path(command[command.index("--input")+1])
        sig=old["signature"]
        if old["dataset"]=="sim200_dup1_loss1":
            truth=bench.ROOT.parent/f"data/sim200_500/sim200_dup1_loss1/{old['replicate']}/s_trees.tree"
        else:
            truth=bench.ROOT.parent/f"data/sim200_500/{old['dataset']}/{old['replicate']}/s_trees.tree"
        assert bench.digest(source)==sig["input_sha256"] and bench.digest(truth)==sig["truth_sha256"]
        assert str(bench.score(Path(old["log"]).read_text()))==old["final_score"]
        case=dict(dataset=old["dataset"],replicate=old["replicate"],input=str(source),truth=str(truth),
            input_sha256=sig["input_sha256"],truth_sha256=sig["truth_sha256"],
            output=str(args.work/"regression"/old["dataset"]/old["replicate"]))
        binary=binaries["cpp/bin/stelar-pro-cpp"]
        args.native=Path(binary["path"]);args.extra_flags=()
        row=bench.run_one(case,(old["mode"],"cpp",old["mode"]),args,
            dict(cpp_binary_sha256=binary["sha256"],native_backend_sha256="native-cpp"))
        if row["exit_code"]:
            raise RuntimeError(row["log"])
        check=dict(dataset=old["dataset"],replicate=old["replicate"],mode=old["mode"],
            same_bytes=Path(row["tree"]).read_bytes()==Path(old["tree"]).read_bytes(),
            same_topology=bench.topology(bench.read_tree(Path(row["tree"])))==bench.topology(bench.read_tree(Path(old["tree"]))),
            same_unrooted_topology=bench.compare_newicks(bench.read_tree(Path(row["tree"])),bench.read_tree(Path(old["tree"]))).raw_rf==0,
            same_score=row["final_score"]==old["final_score"],
            same_candidates=row["candidate_clusters"]==old["candidate_clusters"],
            same_weight_calls=row["weight_calls"]==old["weight_calls"],
            reference=old,current=row)
        results.append(check);regression_report(args.work,results)
        print("REGRESSION",case["dataset"],case["replicate"],old["mode"],
              {k:v for k,v in check.items() if k.startswith("same_")},flush=True)
        if not all(check[key] for key in ("same_topology","same_score","same_candidates","same_weight_calls")):
            raise RuntimeError("Regression mismatch: inspect saved and current artifacts before benchmarking")
    return results


def benchmark_report(work):
    rows=[]
    for name,label,mode,_,_ in METHODS:
        path=work/"benchmark-5000"/"R1"/name/"row.json"
        if not path.exists():continue
        row=load(path)
        if row["exit_code"]==0:
            row=(s2_metrics if mode=="s2" else s3_metrics)(row)
            row["total_scored_splits"]=sum(row["weight_calls"])
            row["all_weight_seconds"]=sum(row["weight_seconds"])
            row["candidate_seconds"]=row["stats"]["candidate_seconds"]
            row["final_total_splits"]=row["stats"]["splits"]
        rows.append(dict(row,label=label))
    bench.save(work/"benchmark-5000-results.json",rows)
    fields=["label","wall_seconds","rf_percent","peak_ram_mib","gpu_peak_sampled_mib","candidate_clusters","final_total_splits","final_scored_splits","total_scored_splits","candidate_seconds","all_weight_seconds","disco_components","inserted_leaves","placement_seconds","group_seconds","nni_seconds","final_score","exit_code","log","tree"]
    with (work/"benchmark-5000-results.csv").open("w") as out:
        writer=csv.DictWriter(out,fields);writer.writeheader();writer.writerows({k:r.get(k) for k in fields} for r in rows)
    lines=["# New 5000-taxon dup1/loss1: R1 method comparison", "",
        "All methods use the same new R1 true-gene input (1,000 families; 5,001 labels with the outgroup), I2, strict CUDA, 28 CPU workers, default seed/four S3 rounds, and no cross-tree splits. One sequential run per method. Full dataset statistics and simulation provenance are in the dataset SUMMARY.md. Current binaries and source HEAD are recorded in build-manifest.json. This is a new FAST-mode realization, not the prior COMPAT 2000-taxon loss-0.1 dataset.", "",
        "| Method | Wall s | RF error | Peak RAM MiB | Sampled VRAM MiB | Final candidate clades | All final DP splits | Final scored splits | Scored splits across all calls | All CUDA weights s |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    good=[r for r in rows if r["exit_code"]==0]
    for r in good:
        lines.append(f"| {r['label']} | {r['wall_seconds']:.2f} | {r['rf_percent']:.3f}% | {r['peak_ram_mib']:.1f} | {r['gpu_peak_sampled_mib']} | {r['candidate_clusters']:,} | {r['final_total_splits']:,} | {r['final_scored_splits']:,} | {r['total_scored_splits']:,} | {r['all_weight_seconds']:.2f} |")
    lines += ["", "Candidate clades are eligible non-root clades, including admitted singletons. Scored splits are the root-reachable transitions submitted to each weight call (zero-weight cherries may be short-circuited). Across-all-calls counts are summed, not globally deduplicated: S3 includes its separate backbone and, for the alternative, group DPs. Only four full guide trees feed S3's final DP. Peak RAM is GNU-time RSS; VRAM is 0.1-second process-attributed sampling, a lower bound which can miss brief placement buffers. Timings are single runs, not medians.", "",
        "## Preparation and completion", "",
        "| Method | Candidate/guide prep s | DISCO components | Inserted leaves | Placement s | Group construction s | NNI s |",
        "|---|---:|---:|---:|---:|---:|---:|"]
    for r in good:
        v=lambda key:f"{r[key]:,.2f}" if key in r else "—"
        lines.append(f"| {r['label']} | {r['candidate_seconds']:.2f} | {r.get('disco_components','—')} | {r.get('inserted_leaves','—')} | {v('placement_seconds')} | {v('group_seconds')} | {v('nni_seconds')} |")
    if good:
        reference=good[0]
        reference_tree=bench.read_tree(Path(reference["tree"]))
        lines += ["", "## Outputs compared with strict S2", "",
            "| Method | Exact triplet score | Same rooted topology | Unrooted RF distance to strict S2 |",
            "|---|---:|---|---:|"]
        for r in good:
            candidate_tree=bench.read_tree(Path(r["tree"]))
            rooted=bench.topology(candidate_tree)==bench.topology(reference_tree)
            distance=bench.compare_newicks(candidate_tree,reference_tree).raw_rf
            lines.append(f"| {r['label']} | {r['final_score']} | {'Yes' if rooted else 'No'} | {distance} |")
    lines += ["", "S2 duplication scope adds observed sister-locus eligibility. Guide-bounded and top-down preserve original speciation exclusions but target all species in the residual top component. Exhaustive adds S1 candidates and global DISCO completion. These are different candidate recipes, not mere kernel selectors. The top-down/guide overlays retain an older, serial per-tree extraction path, so their timings also reflect that implementation difference. S3 partition DP is its existing local duplication-scope backbone recipe applied to groups; it does not rerun DISCO on each restricted gene forest.", "",
        "Per-run logs, commands, trees, resource records and GPU samples are in benchmark-5000/R1/. Exact scores and phase counts are in the JSON/CSV files."]
    (work/"BENCHMARK-5000.md").write_text("\n".join(lines)+"\n")
    return rows


def benchmark(args,binaries):
    assert (args.data/"COMPLETE.json").exists(),"Validate all five replicates before inference"
    for index in range(1,6):
        independent=load(args.data/f"R{index}/independent-cpp-audit.json")
        assert independent["all_binary"] and independent["families"]==1000 and independent["species"]==5001
    source,truth=args.data/"R1/all_gt.tre",args.data/"R1/s_tree.trees"
    case=dict(dataset=args.data.name,replicate="R1",input=str(source),truth=str(truth),
        input_sha256=bench.digest(source),truth_sha256=bench.digest(truth),
        output=str(args.work/"benchmark-5000"/"R1"))
    bench.save(args.work/"benchmark-5000-input.json",case)
    for name,_,mode,relative,flags in METHODS:
        binary=binaries[relative];args.native=Path(binary["path"]);args.extra_flags=flags
        row=bench.run_one(case,(name,"cpp",mode),args,
            dict(cpp_binary_sha256=binary["sha256"],native_backend_sha256="native-cpp"))
        benchmark_report(args.work)
        if row["exit_code"]:raise RuntimeError(f"Benchmark failed: {row['log']}")
    assert bench.digest(source)==case["input_sha256"] and bench.digest(truth)==case["truth_sha256"]
    bench.save(args.work/"current.json",dict(status="complete",stage="benchmark",runs=len(METHODS)))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work",type=Path,required=True)
    parser.add_argument("--data",type=Path,required=True)
    parser.add_argument("--stage",choices=("regression","benchmark","report"),required=True)
    args=parser.parse_args();args.work=args.work.resolve();args.data=args.data.resolve()
    args.work.mkdir(parents=True,exist_ok=True)
    args.threads,args.intersection,args.sample_interval,args.timeout,args.xmx=28,"I2",.1,14400,"unused"
    if args.stage=="report":benchmark_report(args.work);return
    binaries=archive(args.work)
    if args.stage=="regression":regression(args,binaries)
    else:benchmark(args,binaries)
    bench.save(args.work/f"{args.stage}-complete.json",dict(status="complete"))


if __name__=="__main__":main()
