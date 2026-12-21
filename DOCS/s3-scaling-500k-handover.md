# S3 scaling to 500K and beyond: what broke, what changed, results

Branch `stelar-pro-new`, base `4d8e722`. The S3 changes are commit `a7fae99`. Section 8 describes the later port of these changes to S2.
Every change keeps the output exact: the inferred tree is byte-identical to the one the earlier code infers for the same input.
All runs in sections 1 to 7 are **S3** (`--search-space s3`). Section 8 covers S2.

## 1. Results

Machine: one vast.ai instance with an RTX 4090 (24 GB), 2 x EPYC 7702 under a 30.6-CPU quota, and a 730 GB container memory limit.
Every run used `--search-space s3 --intersection I2 --gpu-strict -t 32` on the SimPhy-X data sets of
`DOCS/scalability-simulation-setup.md` (1,000 gene trees, dup1_loss1, population 45.5M).

| Run | Code | Wall | Peak RAM | Peak VRAM (MiB) | Output md5 |
|---|---|---|---|---|---|
| S3 250K | ca83f55 (Dec 15, another machine) | 1:32:38 | 23.36 GiB | 18,152 | 4b5a7416eb0e |
| S3 250K | new, with the gene-tree side forced into 3 GB tiles | 41:15 | 24.05 GiB | 18,132 | 4b5a7416eb0e (same) |
| S3 500K | first fixes only (memory caps and block tiling, thread kernel) | 4:33:15 | 47.55 GiB | 18,098 | 386c8dcf056e |
| S3 500K | new | **59:21** | 47.60 GiB | 18,098 | 386c8dcf056e (same) |

The new 250K run also scored its final candidates a second time with the block kernel, to compare kernels (230 s pruned against 622 s block).
Without that pass it takes about 31 minutes.

### Phase times (seconds)

| Phase | S3 250K, Dec 15 | S3 250K, new | S3 500K, first fixes | S3 500K, new |
|---|---|---|---|---|
| Gene preprocessing | 203 | 111 | 417 | 241 |
| Parse into compact form | | 74 | 570 | 160 |
| Observation preparation | 400 | 161 | 1,283 | 351 |
| Colour index | 410 | 37 | 1,375 | 62 |
| Triplet NNI, per round (4 rounds) | 375-388 | 190-242 | 1,535-1,916 | 331-381 |
| Placements and partition matrices, per round | | about 75 | about 210 | about 185 |
| Final scoring | 2,552 | 230 | 4,768 | 452 |
| **Total** | **5,558** | **2,472** | **16,391** | **3,557** |

The 500K comparison runs on the same machine, so its ratios are measured. The Dec 15 column ran on a different machine and is indicative only.

Where the new 500K run spends its time: NNI 1,400 s (39%), placements and matrices 740 s, final scoring 452 s, observation preparation 351 s, preprocessing and parsing 401 s.
NNI now keeps 23-25 cores busy, against 7-9 before.

## 2. What broke

From the co-author's analysis of the stopped S3 1M run, compared with the Dec 15-16 runs:

1. **Final scoring above about 430K taxa.** The gene-tree side of the compact I2 layout outgrows the 8.9 GB layout limit of a 24 GB card (20.5 GB at 1M). The partitions were then cut into batches in storage order, so each of 16,698 batches at 1M repacked and uploaded about 480 gene trees to score a few thousand partitions. The projection was about 90 h for this step alone.
2. **Memory caps fixed at compile time.** The 2 GiB preprocessing admission budget let only 5 families run in parallel at 1M. The 256 MiB UPGMA scratch budget left one worker.
3. **Serial phases.** The 1M run used 1.85 of 30 cores on average. Parsing, observation preparation and the colour index ran on one or two cores, and NNI on a few.

## 3. Changes

### Final scoring (`cpp/cuda/backend.cu`, new `cpp/include/stelar/compact_tiles.hpp`)

- **Block-pair tiling.** The gene trees are cut into blocks whose packed size fits a share of the layout limit. Each partition goes to the tile of its pair (block of side A, block of side B), and the tiles are ordered by tree pair. A tile packs at most two blocks, so there are at most b(b+1)/2 + 1 tiles. S3 500K needs 3 tiles.
- **Range-pruned kernel, the S2 and S3 default.** Species get ranks from the leaf order of the candidate tree with the most species. Every side of a candidate and of a partition gets the [min, max] interval of its ranks. Partitions are sorted by a power-of-two width class and then by their low end. One warp per candidate binary-searches, in each class, the partitions whose interval can meet the candidate's, and scores a partition only when the side intervals allow a nonzero term. Each term is f(a, b) = a b (a + b - 2) with a and b the sizes of two side intersections, so it is zero when either intersection is empty. A skipped partition therefore contributes exactly zero, and the integer sums are unchanged. At 10K only 0.11% of candidate-partition pairs pass the test.
- **Cherries.** A candidate whose two sides are single species has weight 0 and is not scored.
- **Kernel choice.** `STELAR_COMPACT_KERNEL=pruned|block|thread` overrides the default. The default is pruned in S2 and S3 (in S2 since section 8), and otherwise block below 8,192 candidates and thread above.

### Memory caps (`cpp/src/core.cpp`, `cpp/include/stelar/preprocessing.hpp`, `cpp/src/s6.cpp`)

- `available_memory_bytes()` reads MemAvailable and every cgroup v1 or v2 limit along the process's cgroup path.
- Preprocessing admission budget: clamp(available / 4, 2 GiB, 64 GiB).
- Partition UPGMA: groups are admitted largest first by a 64 m^2 byte charge within clamp(available / 4, 256 MiB, 32 GiB).

### Parsing and preprocessing (`cpp/include/stelar/compact.hpp`, `cpp/include/stelar/core.hpp`, `cpp/include/stelar/preprocessing.hpp`, `cpp/src/main.cpp`)

- Gene trees are parsed into the compact form in parallel, with a registry per tree merged in input order, so species identifiers are the serial ones. Streamed parsing is used only for regular files, because a non-binary tree needs a second read.
- Buffered scanners for tree and family texts.

### Observation preparation (`cpp/src/indexed.cpp`)

- Families are prepared and looked up in the set pool in parallel. Only the sets and partitions that were not in the pool before the window are interned serially, in family order, so every identifier, partition and frequency is the serial one.
- A window holds four families per worker (at most 64), started largest first, so that few workers wait for the window's last family. Beyond one family per worker, a window stays within a sixteenth of the free memory.

### Colour index (`cpp/src/s6.cpp`, `ColourIndex`)

- Built from `SetPool::visit_members` without allocation or sorting.
- Built in parallel over chunks of consecutive children. Each chunk records, per species, its membership count and last child. Prefix sums over the chunks give every membership its list position and predecessor, so the encoded bytes and block offsets equal those of one serial walk.

### NNI (`cpp/src/s6.cpp`)

- After a move only the subtree of the moved node is laid out again, and the postorder scan resumes at that subtree's first position. Cached choices of untouched nodes stay valid, so each step finds the move a full rescan would find.
- The shared colour state updates only the species whose colour changes.
- In the update, a species' children ascend, so the bucket of each membership is found by a pointer that only moves forward rather than by a binary search.
- The log now reports evaluations, recoloured species and updated memberships per round.

### Placement (`cpp/include/stelar/core.hpp`, `cpp/cuda/dense_placement.cuh`, `cpp/src/s6.cpp`)

- Dense placement reuses its result rows across query batches instead of allocating 16 MiB of fresh rows per batch.

## 4. Verification

- **Unit tests.** `make test` (33 parity cases) and `make test-gpu` pass on an RTX 3050 (sm_86) and an RTX 4090 (sm_89). New tests:
  - `tile_plans` and `tiled_weights`: block-pair plans stay within their bound, and tiled weights equal the CPU oracle.
  - `pruned_weights`: pruned, thread and block kernels against the CPU oracle, in modes 1 to 3, in one piece and in tiles.
  - A 128-bit pruned case in which every warp lane carries more than 64 bits. A deliberately broken warp reduction makes it fail, so it reaches that code.
  - `indexed_interning_matches_bitsets`, `check_buffered_scanners`, `check_admitted_group_trees`.
  - `check_nni_against_reference`: incremental NNI against a full-rescan reference.
  - Chunked colour-index builds with 1 to 64 workers and 5,000 species, against the single-chunk build.
  - Reused placement rows, forwards and backwards across passes.
- **End-to-end identity.** 2K `f2fdcda4f164`, 5K `83b04165f222` and 10K `de5e7a2d9755` equal the earlier code. S3 250K equals the Dec 15 run with the gene-tree side forced into 6 tiles. S3 500K equals the first-fixes run, which itself scored in 3 tiles with the thread kernel.
- **Reviews.** Two independent read-only code reviews of the kernel, placement, colour index, observation and NNI changes found no exactness problem. Their robustness findings are fixed: partition extent check, window memory cap and overflow guards.

## 5. Running larger inputs

```
STELAR_LOG_RSS=1 cpp/bin/stelar-pro-cpp -i all_gt.tre -o out.tre \
    --search-space s3 --intersection I2 --gpu-strict -t 32
```

- `ASTER-Linux/bin/astral-pro3` and `scripts/` must sit next to `cpp/`. Without them the binary falls back to a slow Python resolver.
- A 24 GB GPU is enough: the final scoring tiles itself to the layout limit.
- **S3 1M has not been run with the new code.** Its input is simulated (1,251,663,307 gene leaves, the co-author's protocol) and kept on the stopped instance. Scaling each phase by its measured 250K-to-500K growth gives about 2 to 3 hours and about 95 to 100 GiB of peak RAM. This is a projection, not a measurement, so a box with at least 128 GB of usable memory is advisable.

### Environment switches added in this work

| Variable | Effect |
|---|---|
| `STELAR_COMPACT_KERNEL=pruned\|block\|thread` | Final-scoring kernel (pruned by default in S2 and S3) |
| `STELAR_COMPACT_LIMIT_MB=x` | Compact layout limit in MiB (fractions allowed), for example to force tiles |
| `STELAR_WEIGHT_BENCH=N` | For weight calls with at least N candidates, time each kernel and check that they agree |
| `STELAR_WEIGHT_BENCH_KERNELS=a,b` | Kernels for that benchmark. The first one's weights are returned |
| `STELAR_I2_ORDER=desc\|asc` | Candidate order by size (off by default, slower on the thread kernel) |

## 6. Remaining ideas

Ordered by their share of the new S3 500K run.

1. **NNI (39%).** Each round hits the move cap 20 + sqrt(n) log2 n (13,406 at 500K, 19,951 at 1M) and updates about 128G memberships at about 2.7 ns each. The update is memory bound. Exact options are a more compact count layout or evaluating several nodes of one scan in parallel with the serial choice kept. A lower move cap or fewer rounds (`--s3-rounds`) would save the most, but they change the output and are a modelling decision.
2. **Placements and partition matrices (21%).** Dense placement plans the forest again in each of its 5 passes. Its host part (37 s per round) could cache the plan across passes.
3. **Final scoring (13%).** The fit check and tile planning take 106 s on one core and could run in parallel. Tiles of cross-tree partitions prune worse (tile 3 at 500K took 160 s for 6.3M partitions, tile 1 82 s for 48M). A species order from more than one candidate tree may help.
4. **Observation preparation (10%).** It still runs at 6.5 cores because the novel sets are interned serially.
5. **S2.** Done, see section 8.

## 7. Run records

The logs, per-phase CPU and GPU samples, queue scripts and build and test logs of these runs are in
`/home/aaniksahaa/research/stelar-pro-vast-runs/vast-20261220/`, outside this repository (`runs/e2-250k-new10`, `runs/e3-500k-s3`, `runs/e4-500k-new10`, `runs/milestones.txt`).

## 8. S2 and identity on varied model conditions

After the S3 work, the S3 output was checked against the earlier code on varied model conditions, and the changes that apply to S2 were ported to it.
The runs below used a lab desktop with an RTX 4090 (24 GB), 24 cores and 31 GB of RAM, with `--intersection I2 --gpu-strict -t 16`.

### Identity on varied model conditions

SimPhy-X 13ccb97 (fast mode) data sets of 1,000 gene trees, with the protocol of `DOCS/scalability-simulation-setup.md` except for the varied parameter:

- 500 species with duplication 1, loss 1 and population 47M, and one variation of it at a time: no duplication, loss 0.1, duplication 5, population 9.5M (low ILS), population 237M (high ILS), and 100 gene trees. S3 ran two replicates of each, S2 the first.
- 2K and 5K species with duplication 1 and loss 1 (S3 on both, S2 on 2K).

The old code `4d8e722` and the new code gave byte-identical trees on all 23 runs (S3 on 16, S2 on 7). This holds both for `1c0619f` and for the S2 changes below.

### S2 results

S2 data sets of 1,000 gene trees (duplication 1, loss 1, population about 46M, seed 9644), same machine for every run:

| Species | Wall, old `4d8e722` | Wall, new | Weights (s) | Candidate insertion (s) | Peak RAM (GiB) | Output md5 |
|---|---|---|---|---|---|---|
| 10K | 1:50 | **0:20** | 72.2 to 4.2 | 17.4 to 5.0 | 2.75 to 2.37 | 38c54bb66794 (same) |
| 20K | 5:05 | **0:43** | 223.2 to 9.0 | 40.1 to 10.9 | 5.16 to 4.99 | 304f4771384d (same) |
| 50K | 32:47 | **2:23** | 1,735.9 to 41.1 | 111.6 to 26.9 | 19.31 to 17.98 | 38c49653eb6c (same) |

### S2 changes

- **Final scoring** (`cpp/cuda/backend.cu`). The range-pruned kernel of section 3 is now the default in S2 too. When pruned tiles do not fit, the tiles are scored again without pruning before the general indexed path is tried. A failed allocation no longer leaves its error behind for the next launch check. The tile sort keeps a warp of headroom below 2^32 partitions.
- **Tree reading** (`cpp/src/core.cpp`, `cpp/src/main.cpp`, `cpp/include/stelar/compact.hpp`). The gene trees that are not streamed (S1, S2 and the non-binary S3 fallback) are parsed in parallel windows, with a registry per tree merged in input order, as in section 3. The compact reader now uses the same code.
- **Candidate insertion** (`cpp/src/indexed.cpp`, `CandidateSpace::has_split`, `SetPool::only_with`). S2 inserts about 250K completed DISCO components at 20K species, and the lookups of their sets in the pool used to compare members, at a cost of the set size per node.
  - Windows of trees are prepared and looked up in parallel, and only the sets that were not in the pool before the window are interned serially, in tree order (as for observations in section 3). A window stays within a sixteenth of the free memory beyond one tree per worker.
  - In a tree whose leaves are distinct species, a node's fingerprint is the sum of its children's, so no occurrence bags are built.
  - Entries whose set is already there and marked, and splits already there, skip the serial pass, since these flags and splits are only ever added.
  - A child entry takes the set of the child's own node entry. When the two sides of a binary node already form a split, their union is in the pool, because every split is added with the union of its sides as its parent. If one set alone has the node's fingerprint, that is the node's set, and no members are compared. Otherwise the members are compared as before.
  - At 20K the serial pass went from 15.3 s to 1.2 s. The remaining time is the largest component of each window (critical path 9.2 s of 9.3 s).

### S2 verification

- `make test` (33 parity cases, with a Java 21 reference build) and `make test-gpu` pass on an RTX 4090. New tests:
  - `random_candidate_insertion`: parallel insertion of 600 random single-copy and multi-copy trees, with polytomies and duplications, against serial insertion, for both settings of `original`.
  - Parallel candidate insertion with 1 to 64 workers on the earlier fixture.
  - Parallel tree reading with 1 to 64 workers against serial reading, including quoted names, comments and a malformed file.
  - Pruned-tile fallback: the tile limit is bisected to the smallest one that fits pruned tiles (8,638 bytes on the fixture), and just below it the unpruned tiles must give the oracle's weights.
- A tile-limit sweep on 2K S2 and S3 (64, 8 and 2 MiB in tiles, 0.03 and 0 MiB through the unpruned retry and the general path) gave the same trees.
- Two independent read-only code reviews of these changes found no exactness problem. Their robustness findings are fixed: memory caps for both windows, the unpruned retry, CUDA error clearing, bounds and freeze guards.

The run logs and summaries (`summary.tsv`, `summary-new5.tsv`) are in `~/phylogeny/stelar-pro-oldnew-20261221` on the lab desktop, outside this repository.
