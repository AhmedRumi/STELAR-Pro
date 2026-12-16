# Scalability data sets (100K, 250K): how they were simulated

The STELAR-Pro scalability runs of December 2026 (100K and 250K species) use the `dup1/loss1` data sets
described here. The smaller sizes of the same family (1K, 2K, 5K, 10K, 20K, 50K) were made the same way.

## Simulator

- **SimPhy-X, commit `13ccb97`, FAST mode** (`-XM fast`, `-XT 32`).
  - FAST uses the same model as SimPhy 1.0.2, but gives every locus its own independent random stream and
    does not use arbitrary precision.
  - The gene trees are therefore statistically equivalent to SimPhy 1.0.2's, but **not byte-identical** to
    them.
  - COMPAT mode (`-XM compat`, the SimPhy-X default) is byte-identical to SimPhy 1.0.2. The ASTRAL-X
    revision data sets use COMPAT; these scalability data sets do not.
- 1000 gene families per replicate, 5 replicates (R1-R5). The scalability runs used **R1**.

## Exact command (100K, R1)

```
simphy-x-13ccb97 -XM fast -XT 32 -sl f:100000 -rs 1 -rl f:1000 -rg 1 -sb f:0.000000005 -sd f:0 \
  -st ln:21.25,0.2 -so f:1 -si f:1 -sp f:45600000 -su ln:-21.9,0.1 -hh f:1 -hs ln:1.5,1 \
  -hl ln:1.551533,0.6931472 -hg ln:1.5,1 -lb f:2.0466e-10 -ld f:2.0466e-10 -lt f:0 -cs 9644 -v 3 \
  -o <out>/simphy_raw -ot 0 -op 1
```

The other sizes and replicates differ only in the following:

| item | values |
|---|---|
| species (`-sl`) | 1000, 2000, 5000, 10000, 20000, 50000, 100000, 250000 |
| population size (`-sp`, also in the folder name) | 1K 47.3M, 2K 45.8M, 5K 45.6M, 10K 45.5M, 20K 46.1M, 50K 45.5M, 100K 45.6M, 250K 45.5M |
| seed (`-cs`) | R1 9644, R2 9645, R3 9646, R4 9647, R5 9648 (same seeds at every size) |

Duplication and loss ("dup1/loss1") use equal rates, `-lb = -ld = 2.0466e-10`, with no transfer (`-lt 0`).

## From SimPhy output to the input files

Each replicate folder `data/taxa<N>_gt1000_dup1_loss1_pop<P>/R<k>/` contains:

- `all_gt.tre`: the 1000 gene trees, one per line. Leaf labels are normalised from SimPhy's
  `species_locus_copy` to the species name.
- `s_tree.trees`: the true species tree.
- `input-preparation.json`: SHA-256 of the input, reference and normalised files, plus counts.
- `simphy.command`: the exact command.
- `source.txt`: where the replicate was generated.

The raw per-locus SimPhy output was deleted after preparation.

| data set (R1) | gene leaves | `all_gt.tre` | SimPhy-X wall / peak RSS (32 threads, bk3) |
|---|---:|---:|---|
| 100K | 124,788,515 | 3.5 GB | 1:16-1:46 min / 4.7-5.3 GB (R1-R5) |
| 250K | 311,977,777 | 8.9 GB | 2:42-4:34 min / 12-13 GB (R1-R5) |

## Where the files are

bk3: `/mnt/disk1/phylogeny/stelar-pro-cover-20261202/`
- `sim/<data set>/R<k>/`: `simphy.command`, `simphy.log`, `simphy.time.txt`, `prepare.time.txt`.
- `data/<data set>/R<k>/`: the prepared input files listed above.
- `tools/simphy-x-13ccb97`: the binary used.

The loss-0.1 data sets in the same folder (`*_dup1_loss0.1_*`, summarised in `data/DATASETS.md`) are a
different family, and the scalability runs did not use them.

## Scalability runs on this data (for reference)

One RTX 4090 (vast), `-t 32 --intersection I2 --gpu-strict`, R1.

| run | time | peak RAM | peak VRAM | RF |
|---|---|---|---|---|
| S3 100K | 25:33 | 9.97 GiB | 18.2 GB | 0.0151 |
| S3 250K | 1:32:38 | 23.4 GiB | 18.2 GB | 0.0082 |
| S2 50K | 37:02 | 20.0 GiB | 9.3 GB | 0.0065 |
| S2 100K | 2:42:04 | 44.1 GiB | 9.3 GB | 0.0062 |

- S3 timings use build `ca83f55`; S2 timings use the tile fix in `c434332`.
- Results are on bk3 under `runs/vast-20261215` and `runs/vast-20261216` in the same folder.

## New sizes (for example 1M)

- Use the same command with `-sl f:<N>`, a population size of about 45.5M, and seeds 9644-9648.
- Keep `-XM fast` so the new data set matches this family.
- From the table above, expect roughly 4x the 250K cost: about 36 GB of `all_gt.tre` and on the order of 50 GB
  of SimPhy-X RAM. This is an estimate, not a measurement.
