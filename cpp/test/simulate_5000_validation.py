#!/usr/bin/env python3
"""Reproduce the 2K model parameters at 5K, loss ratio 1; audit every family."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import statistics
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from calculate_rf_rate import profile_newick
from prepare_gdl_input import prepare
from uniquify_leaves import _leaf_label_spans


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            value.update(block)
    return value.hexdigest()


def save(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n")


def quantile(values, fraction):
    values = sorted(values)
    return values[round((len(values)-1)*fraction)]


def audit(data):
    rows = []
    for index in range(1, 6):
        rep = data / f"R{index}"
        rep.mkdir(exist_ok=True)
        original = data / "simphy_raw" / str(index)
        files = sorted(original.glob("g_trees*.trees"), key=lambda p: int(re.search(r"\d+",p.stem)[0]))
        if len(files) != 1000:
            raise RuntimeError(f"R{index}: expected 1000 families, found {len(files)}")
        truth = rep / "s_tree.trees"
        if not truth.exists():
            shutil.copy2(original / "s_tree.trees", truth)
        taxa = set(profile_newick(truth.read_text()).taxa)
        assert len(taxa) == 5001 and "0" in taxa
        raw = rep / "all_gt_copy_labels.tre"
        if not raw.exists():
            with raw.open("w") as out:
                for path in files:
                    text = path.read_text().replace("[&R]", "").replace("\n", " ").strip()
                    assert text.count(";") == 1 and text.endswith(";")
                    out.write(text + "\n")
        normalized, metadata = rep / "all_gt.tre", rep / "input-preparation.json"
        if not metadata.exists():
            prepare(argparse.Namespace(input=str(raw), reference=str(truth), output=str(normalized),
                                       metadata=str(metadata), expected_genes=1000))
        counts, species_counts, multicopy, extras, outgroup_copies = [], [], [], [], []
        union = set()
        with normalized.open() as stream, (rep / "family_statistics.csv").open("w") as out:
            writer = csv.writer(out)
            writer.writerow(["family", "leaves", "distinct_species", "missing_species", "multicopy_species", "extra_copies", "outgroup_copies"])
            for family, line in enumerate(stream, 1):
                spans = _leaf_label_spans(line)
                labels = [token[1:-1].replace("''", "'") if token.startswith("'") else token for _,_,token in spans]
                freq = Counter(labels)
                assert set(freq) <= taxa and line.count("(") == line.count(")") and line.rstrip().endswith(";")
                assert line.count("(") == len(labels)-1, f"nonbinary family {family}"
                assert all(float(x) >= 0 for x in re.findall(r":([0-9.eE+-]+)", line))
                counts.append(len(labels)); species_counts.append(len(freq))
                multicopy.append(sum(count > 1 for count in freq.values()))
                extras.append(len(labels)-len(freq)); outgroup_copies.append(freq.get("0",0))
                union.update(freq)
                writer.writerow([family,len(labels),len(freq),len(taxa)-len(freq),multicopy[-1],extras[-1],outgroup_copies[-1]])
        meta = json.loads(metadata.read_text())
        assert len(counts)==meta["gene_trees"]==1000 and sum(counts)==meta["gene_leaves"]
        assert digest(normalized)==meta["normalized_sha256"] and union==taxa and not meta["missing_species"]
        audit_json=rep/"independent-cpp-audit.json"
        subprocess.run([str(ROOT/"cpp/build/audit_simulated_forest"),str(normalized),str(truth),str(audit_json)],check=True)
        independent=json.loads(audit_json.read_text())
        assert independent["all_binary"] and independent["families"]==len(counts) and independent["species"]==len(taxa)
        assert independent["total_gene_leaves"]==sum(counts) and independent["sum_distinct_species"]==sum(species_counts)
        assert independent["sum_multicopy_species"]==sum(multicopy) and independent["min_gene_leaves"]==min(counts) and independent["max_gene_leaves"]==max(counts)
        row = dict(replicate=f"R{index}", gene_families=1000, ingroup_species=5000,
            reference_species=len(taxa), observed_species=len(union), missing_union_species=0,
            total_gene_leaves=sum(counts), mean_gene_leaves=statistics.fmean(counts),
            min_gene_leaves=min(counts), median_gene_leaves=statistics.median(counts),
            p95_gene_leaves=quantile(counts,.95), max_gene_leaves=max(counts),
            mean_distinct_species=statistics.fmean(species_counts),
            mean_species_missing_percent=100*(1-statistics.fmean(species_counts)/len(taxa)),
            mean_multicopy_species=statistics.fmean(multicopy), mean_extra_copies=statistics.fmean(extras),
            copies_per_observed_species=sum(counts)/sum(species_counts),
            all_gene_outgroups_single_copy=all(count==1 for count in outgroup_copies),
            species_tree_sha256=digest(truth), input_sha256=digest(normalized))
        rows.append(row)
        save(rep / "statistics.json",row)
        print("AUDITED", json.dumps(row),flush=True)
    assert len({row["species_tree_sha256"] for row in rows})==5
    assert len({row["input_sha256"] for row in rows})==5
    save(data / "statistics.json", rows)
    with (data / "statistics.csv").open("w") as out:
        writer=csv.DictWriter(out,list(rows[0]));writer.writeheader();writer.writerows(rows)
    lines=["# 5000-taxon dup1/loss1 simulation audit", "",
        "Five replicates, each with 1,000 true gene-family trees. Parameters match the existing 2000-taxon loss-0.1 model except taxon count 5,000 and loss rate 2.0466e-10 (loss/duplication rate ratio 1 instead of 0.1). Population stays 45,800,000; no new ILS calibration was performed. Outgroup 0 adds one label, so inference sees 5,001 species. These are simulated true gene trees, not estimated gene trees.", "",
        "Simulator: SimPhy-X 13ccb9712bec51efaa915f9969f9da62732d314e, FAST mode, 28 threads, seed 9644, five species-tree replicates in one command. FAST mode follows the documented scalability-data protocol: same model/distributions as COMPAT, independent replicate/locus random streams, not byte-identical realizations. The 2K parameter reference used COMPAT. The slow original-SimPhy attempt was stopped and preserved separately. Exact executable hash, command, environment, logs and resource use are recorded. SIMPHY_MAXLEAVES=100000 only raises the simulator's safety ceiling; it changes no rate parameter.", "",
        "| Rep | Families | Species incl. outgroup | Total gene leaves | Mean leaves/family | Mean species/family | Mean missing species % | Copies / observed species |",
        "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        lines.append(f"| {r['replicate']} | 1,000 | {r['observed_species']:,} | {r['total_gene_leaves']:,} | {r['mean_gene_leaves']:.1f} | {r['mean_distinct_species']:.1f} | {r['mean_species_missing_percent']:.2f}% | {r['copies_per_observed_species']:.3f} |")
    lines += ["", "All 5,000 families were checked: one terminated binary Newick tree per family, balanced topology, nonnegative numeric branch lengths, copy labels map to reference species, exactly 1,000 families per replicate, 5,001 species in the union, matching input hashes/counts, and five distinct species-tree and gene-input hashes. An independent C++ parser rechecked all trees' binary topology, complete species universe, and exact leaf/distinct-species/multicopy/min/max counts against Python; independent-cpp-audit.json records the results. Raw copy-labelled trees and every per-locus source file are preserved. family_statistics.csv records per-family coverage and copy counts. Dup1/loss1 are rate settings, not a claim of exactly one duplication or loss per species or gene."]
    (data / "SUMMARY.md").write_text("\n".join(lines)+"\n")
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data",type=Path,required=True)
    parser.add_argument("--simulator",type=Path,default=ROOT/"cpp/validation/upgrades-and-5000-20261230/tools/simphy-x/bin/simphy-x")
    parser.add_argument("--audit-only",action="store_true")
    args=parser.parse_args(); data=args.data.resolve(); data.mkdir(parents=True,exist_ok=True)
    if not args.audit_only:
        command=[str(args.simulator.resolve()),"-XM","fast","-XT","28","-sl","f:5000","-rs","5","-rl","f:1000","-rg","1",
            "-sb","f:0.000000005","-sd","f:0","-st","ln:21.25,0.2","-so","f:1","-si","f:1",
            "-sp","f:45800000","-su","ln:-21.9,0.1","-hh","f:1","-hs","ln:1.5,1",
            "-hl","ln:1.551533,0.6931472","-hg","ln:1.5,1","-lb","f:2.0466e-10",
            "-ld","f:2.0466e-10","-lt","f:0","-cs","9644","-v","3","-o",str(data/"simphy_raw"),"-ot","0","-op","1"]
        save(data/"simulation-manifest.json",dict(command=command,environment={"SIMPHY_MAXLEAVES":"100000"},
            executable_sha256=digest(Path(command[0])),reference_command=str(ROOT.parent/"data/taxa2000_gt1000_dup1_loss0.1_pop45800000/simphy.command"),
            differences={"ingroup_taxa":[2000,5000],"loss_rate":[2.0466e-11,2.0466e-10],"sampling_mode":["compat","fast"]},
            simulator_source="https://github.com/aaniksahaa/simphy-x/tree/13ccb9712bec51efaa915f9969f9da62732d314e",
            seed=9644,replicates=5,genes_per_replicate=1000))
        if not (data/"SIMULATION_SUCCESS.json").exists():
            if (data/"simphy_raw").exists():
                raise RuntimeError("Existing partial simulation; inspect it and choose a new output folder, never overwrite")
            env=dict(os.environ,SIMPHY_MAXLEAVES="100000")
            timed=["/usr/bin/time","-f","wall_seconds=%e\nuser_seconds=%U\nsystem_seconds=%S\npeak_rss_kib=%M\nexit_code=%x","-o",str(data/"simulation-resource.txt"),*command]
            print("SIMULATION_START",str(data/"simulation.log"),flush=True)
            with (data/"simulation.log").open("w") as log:
                result=subprocess.run(timed,cwd=ROOT,env=env,stdout=log,stderr=subprocess.STDOUT)
            if result.returncode:
                raise RuntimeError(f"Simulation failed with exit {result.returncode}; see simulation.log")
            save(data/"SIMULATION_SUCCESS.json",dict(exit_code=0))
    audit(data)
    save(data/"COMPLETE.json",dict(replicates=5,gene_families=5000,validated=True))


if __name__=="__main__":
    main()
