# C++17 port validation

## S3 candidate correction and efficiency, 2026-12-01

S3 backbone proposal extraction now admits completion-added joins, exactly as
native S2 does. Synthetic joins are candidate sources only; scoring still uses
the original tagged genes. Java source and JNI backends were not changed.
This is an intentional correction to native S3's earlier event-tag filter.

The remaining changes preserve that corrected algorithm: one shared original
observation table, bounded parallel restriction/hash preparation with stable
merges, bounded completion/extraction/disposal of backbone DISCO components,
batched focused CUDA queries with a lazy bounded species-to-partition cache,
parallel independent group UPGMAs, and early graph/build-table cleanup. CPU
placements evaluate independent queries on bounded workers; CUDA consumes
batched queries. RNG decisions and group attachment stay in original order.
I2 remains the default and retains indexed tuples, not per-clade bitsets.

| Check | Result |
|---|---|
| Integrated CPU units | Core, S2 scopes/matrices, S3 and I2 units pass |
| Existing Java comparisons | 33 cases, 0 failures; unchanged modes and small-S3 fallback |
| Completion-corrected reference | 48/48 CPU 1/4-worker and strict-CUDA comparisons pass, for I1/I2, active/fallback S3, S1/S2 and exhaustive/cross-tree paths |
| I1/I2 CLI suite | 192 comparisons, 0 failures; all modes, active S3, cross/exhaustive, score-only and selector/default rejection checks |
| Utility/diagnostic suite | 11 groups pass, including output protection, fixed-tree scoring and unchanged Java utility comparisons |
| CUDA units | Exact 64/128-bit weights, similarity/cross-tree, batched focus, duplicate/reordered queries, selected-cache replacement, 100/101/2000 taxa and forced 1 MiB nonresident staging pass |
| Temporary alternatives | All eight standard CPU/CUDA executables rebuilt; 80/80 selector checks, 23 scope assertions and partition-DP CPU/CUDA oracle tests pass |
| Final core ASan/UBSan | Final preparation/freeze code passes address/undefined-behavior checks; leak detection disabled |

The corrected reference is a frozen pre-optimization build with only backbone
`add_tree(guide, true)` changed to `add_tree(guide, false)`. This isolates the
candidate correction from efficiency changes. The 48 comparisons check exact
output Newick, candidate clades, final and optimization scores, every weight
call's split count, final per-split weights and observation/cluster counts.
Do not interpret these as a claim that active corrected S3 must equal the
unchanged Java S6 filter on all inputs.

The S3 white-box tests additionally compare streaming across 270 components
with an independently collected corrected forest, and check exact serial vs
parallel UPGMA node order, released matrices, original-only observations,
shared-table validation and full-round worker determinism. CUDA tests compare
focused counts with CPU for resident/staged/cache-replacement paths. NVIDIA
Compute Sanitizer is not installed here; no CUDA memory-sanitizer run is claimed.

Evidence: [corrected-reference comparisons](validation/s3-optimizations-20261201/reference-cpu-gpu/results.json),
[I1/I2 CLI comparisons](validation/s3-optimizations-20261201/intersections/parity.json),
[utility checks](validation/s3-optimizations-20261201/utilities/results.json),
[final core sanitizer output](validation/s3-optimizations-20261201/sanitized-core.log),
[temporary selector checks](validation/s3-efficiency-20261201/temporary/cpu-gpu-selectors/summary.json)
and [temporary partition-DP CUDA checks](validation/s3-efficiency-20261201/temporary/partition-dp-final-gpu-tests.log).

The [sequential real-input comparison](validation/s3-optimizations-20261201/benchmark/SUMMARY.md)
uses all ten estimated-gene replicates of `sim200_dup1_loss1` and 2000-taxon R1.
It records whole-command GNU-time wall time/peak RSS and sampled process GPU
memory, with compilation and comparison outside the interval. The reference
contains the same completion-node correction. Full per-run logs, binary/input
hashes, resource samples, exact scores, RF and all-call split counts are retained.
The reported reference timing was repeated after all compilation and testing
had finished; earlier reference folders remain as `cpp-s3-reference-preliminary`.
All eleven optimized runs match the corrected reference in rooted topology,
exact final score, every backbone/final scored-split count and RF.

| S3 I2 input | Reference wall s | Optimized wall s | Reference RSS MiB | Optimized RSS MiB | RF, both |
|---|---:|---:|---:|---:|---:|
| 200 taxa, estimated replicates 01–10, mean | 7.03 | 6.43 | 183.2 | 174.4 | 7.1212% |
| 2000 taxa, R1 | 156.05 | 142.14 | 1212.9 | 1114.1 | 7.3574% |

Sampled GPU peaks were effectively unchanged: about 108 MiB for the small
runs and 266 MiB for R1. These are one sequential replay per input, not
confidence intervals or a promise of the same speedup on other inputs.

## Current temporary executable rollout, 2026-11-30

All eight standard temporary CPU/CUDA executables now expose `--intersection
I1|I2` and default to I2: duplication-scope s2, guide-bounded s2, top-down s2,
and partition-DP s3. Earlier validation used fresh executables in an isolated
validation folder; this rollout updates the usual `temporary-builds/.../bin/`
paths as requested. Previous binaries and the generated partition source were
preserved under `validation/temporary-intersections-rollout-20261130/`.

The duplication and partition-DP recipes now declare the shared objects' actual
source/header dependencies, so standalone builds cannot silently reuse an old
core/main/backend object. The partition overlay was regenerated from current
sources; its local observations and candidate pools use `cfg.intersection`.

The [standard-path check](test/check_temporary_intersections.py) passed **80/80**
checks: explicit I1, explicit I2 and omitted-selector I2 on CPU and strict CUDA;
local/cross/exhaustive s2; small-taxon s3 fallback; active 129-species partition
DPs; and invalid-selector rejection for every executable. It compares rooted
topology, candidate clades, exact objective/final scores and every weight-call
split count. I2 GPU cross markers are required for every backbone, partition
and final call. [Saved results](validation/temporary-intersections-rollout-20261130/checks/summary.json)
and [per-case evidence](validation/temporary-intersections-rollout-20261130/checks/parity.json)
are retained. Production inference source and production executable hashes are
unchanged by this rollout.

```sh
python3 cpp/test/check_temporary_intersections.py --gpu \
  --output cpp/validation/temporary-intersections-rollout-20261130/checks
```

## I2 default validation, 2026-11-30

`--intersection I2` is now the production default for all three native modes,
including fixed-tree scoring, s3 backbone DPs and focused placement queries.
`--intersection I1` preserves the previous bitset/popcount implementation.
Java production sources and original JNI sources were not changed.

I2 retains constant-sized source/range tuples, optional range lists, and shared
immutable leaf orderings with sparse all-copy position rows. It does not retain
one n-bit mask per candidate/observed clade. Distinct-species sum/XOR fingerprints
are built using small-to-large occurrence-bag merging; equal fingerprints are
verified by exact species membership. Scalar source scans use previous-copy
positions; target membership uses binary search. Completed node arrays remain
disposable, while source indexes referenced by novel canonical sets survive.
Compact DISCO components, bounded parallel processing, direct group matrices,
cooperative CUDA partition reduction and exact 64/128-bit scores remain in use.

Final frozen-source checks:

| Area | Result |
|---|---|
| Make CPU/CUDA executables and existing core/S4/S6/CUDA regressions | Pass |
| Indexed CPU oracles | 7 groups pass: sparse rows, duplicate copies, ranges/complements/multi-ranges, collisions, lifetimes, partitions/focus, cross lookup and >64-bit scores |
| Indexed CUDA oracles | Pass: strict-device weights/focus, batching, nonresident staging, memory limits, exact ordered cross-tree joins, full two-seed collisions, multi-range/complement tuples and capacity-one output |
| I1/I2/frozen-I1 CLI comparisons | 225 comparisons, 0 failures; all three modes, CPU 1/4 workers, strict CUDA, cross/exhaustive, fixed-tree scoring; every I2 cross-tree call verified on GPU |
| Default and selector parsing | I2 default; I1/I2 overrides, option order, lowercase/equals syntax and invalid-value rejection pass |
| Fresh Java CPU reference versus native CPU/CUDA | Original 33 cases, 0 failures |
| Actual Java GPU reference versus native CPU/CUDA | 33 cases, 0 failures; Java CUDA cross-tree phase and absence of fallback asserted explicitly |
| Active s3 versus Java CPU | 12 cases: 101/137/200 species, 1/4 rounds and 1/4 workers; exact score, rooted topology and every weight-call split count match |
| Active s3 strict CUDA versus Java | 100/101/2,000-species boundary/scale checks, plus four-round cross-tree checks at 137/200 species with seed -17; all match |
| Active s3 cross-tree: Java GPU versus native GPU | Six cases pass: 100/101/200/2,000 species (one round), 137/200 species (four rounds, seed -17); rooted topology, exact scores and every weight-call split count match |
| Isolated temporary builds | Eight CPU/CUDA executables built without replacing archives; 24 CPU and 14 strict-CUDA checks pass for duplication-scope, guide-bounded, top-down and partition-DP |
| Full real-input replay | All s1/s2/s3 modes match Java on sim200_dup1_loss1 R1, all 1,000 families |
| CLI utilities/diagnostics | 11 groups pass |
| AddressSanitizer + UndefinedBehaviorSanitizer | Indexed CPU suite passes; leak detection disabled for this environment |
| Physical-outside polytomy oracle | Actual unchanged Java parser/hash/partition/weight classes confirm I2's correction below |
| Compute Sanitizer for the new CUDA cross path | Not installed; skip recorded explicitly, not counted as a passed memcheck |

The native CLI comparisons check rooted topology, candidate clade identities,
objective/final scores and every backbone/final scored-split count, not just RF.
[Latest commands and native evidence](validation/intersection-i2-gpu-cross-20261130/native/cli.log),
[fresh Java CPU comparisons](validation/intersection-i2-20261130/final-java-cpu/results.json),
[fresh Java CPU/CUDA comparisons](validation/intersection-i2-20261130/final-java-gpu/results.json),
[active-s3 CPU comparisons](validation/intersection-i2-20261130/final-java-s3-cpu/parity.json)
and [utility checks](validation/intersection-i2-20261130/final-utilities/results.json)
are saved separately from earlier experiments.
Additional [CUDA boundary/scale results](validation/intersection-i2-20261130/final-java-s3-gpu-boundaries/parity.json),
[CUDA cross-tree/seed checks](validation/intersection-i2-20261130/final-java-s3-gpu-cross/parity.json)
and [full real-input results](validation/intersection-i2-20261130/final-real-r1/results.json)
include commands, trees, logs and comparison evidence.
The completed GPU cross-tree port has separate
[actual Java-GPU CLI evidence](validation/intersection-i2-gpu-cross-20261130/java-gpu/results.json),
[GPU cross-tree boundary/scale comparisons](validation/intersection-i2-gpu-cross-20261130/java-gpu-s3-boundaries/parity.json),
[four-round GPU comparisons](validation/intersection-i2-gpu-cross-20261130/java-gpu-s3-four-rounds/parity.json)
and [native GPU memory-check availability record](validation/intersection-i2-gpu-cross-20261130/native/gpu-memcheck.log).

Fresh isolated temporary executables are under
[the temporary validation bin directory](validation/intersection-i2-gpu-cross-20261130/temporary/bin/).
Their [CPU checks](validation/intersection-i2-gpu-cross-20261130/temporary/smoke-cpu.json)
and [GPU checks](validation/intersection-i2-gpu-cross-20261130/temporary/smoke-gpu.json)
match I1/I2 topology, clades, exact scores and every intermediate weight call.
The active partition-DP test executed 33 I2 weight calls and 33 indexed CUDA
cross-tree calls, covering partition DPs as well as backbones and final inference.
[Binary manifests](validation/intersection-i2-gpu-cross-20261130/temporary/manifest-gpu.json)
confirm historical temporary executables were not overwritten.

The full real-input replay uses the same species-mapped estimated R1 input as
the historical validation (201 labels including the outgroup). Exact results:

| Native I2 / Java mode | Final score | Scored splits, in call order |
|---|---:|---|
| s1 / S1 | 198,994,798 | 10,155 |
| s2 / S4 | 433,588,088 | 57,513 |
| s3 / S6 | 433,606,852 | Backbones 5,708 / 5,803 / 5,793 / 5,860; final 211 |

One inference ran at a time with four workers and strict CUDA. This replay
checks correctness; it is not a new ten-replicate timing comparison.
Those real-input runs use the default cross-tree-off setting; GPU cross-tree
coverage is supplied by the dedicated tests above.

One deliberate I1/I2 difference is preserved and tested. In tagged
`(((A,B)S,C,D)S,A)D;`, the non-root polytomy contains all observed species,
but an A copy also exists physically outside it. Java admits that partition;
I2 does likewise (two partitions and AB|CD split weight 2). Existing I1 omits
it (one partition, weight 0). The observed-set difference is empty, but the
physical outside occurrence range is not. This is a Java-parity correction,
not a change in completion, candidate admission, or the triplet objective.
The executable [Java oracle](test/JavaPolytomyReference.java) and
[its result](validation/intersection-i2-20261130/java-polytomy/result.json)
document the distinction.

I2 optional cross-tree construction now has a native indexed CUDA path, including
s3 backbone calls; GPU mode no longer bypasses it for I2. Like Java, it bins
candidate sides by size and searches residual sum/XOR fingerprints on-device.
Both CPU and CUDA now probe the residual hash before performing exact indexed
subset/disjoint checks on possible matches. The CUDA path retains shared sparse
indexes rather than converting candidates to bitsets. Bounded parent/side tiles
prove the output fits the configured capacity, including a one-transition cap;
host sorting restores deterministic CPU-equivalent insertion order. GPU errors
fall back only in non-strict mode. The log marks each CUDA I2 cross-tree call.

Triplet weights and focused placement queries continue to use indexed CUDA.
DISCO missing-scope masks are independent and remain trimmed masks. No full
split-by-partition score table or global triplet tensor is allocated. Java's
own GPU cross-tree path operates on fingerprints alone and handles root splits
on CPU; the native path additionally verifies exact set membership and can
handle the root on-device without changing the resulting candidate set.

Both Make executables were rebuilt here. CMake source/test lists were updated,
but CMake is not installed in this session, so a new CMake build was not tested.
The archived temporary executables were not rebuilt or overwritten; fresh
isolated test executables were built from the adjusted recipes/sources. These are
correctness checks, not a controlled I1-versus-I2 performance study; the timings
below predate I2 and must not be presented as I2 measurements.

Reproduce the I2-specific checks from the repository root:

```bash
make -C cpp -j4 test
make -C cpp -j4 test-gpu
python3 cpp/test/check_intersection_cli.py --native cpp/bin/stelar-pro-cpp-cpu \
  --gpu cpp/bin/stelar-pro-cpp --output cpp/validation/intersections
python3 cpp/test/parity.py --native cpp/bin/stelar-pro-cpp-cpu \
  --gpu cpp/bin/stelar-pro-cpp --java-gpu --output cpp/validation/java-gpu
python3 cpp/test/check_s6_reference.py --native cpp/bin/stelar-pro-cpp \
  --gpu --java-gpu --cross-tree --taxa 100 101 200 2000 --rounds 1 --threads 4 \
  --work cpp/validation/s3-gpu-cross
javac -sourcepath src -d cpp/validation/java-polytomy cpp/test/JavaPolytomyReference.java
java -cp cpp/validation/java-polytomy JavaPolytomyReference \
  cpp/test/fixtures/i2_physical_outside.trees cpp/validation/java-polytomy/result.json
```

## Historical I1 port validation, 2026-11-27

Validated locally on 2026-11-27. Only the new `cpp/` tree was changed; production
Java and original native/JNI sources were not edited. Reference classes were
compiled freshly from the existing Java sources, not taken from an old jar.

Environment: Linux x86-64, Intel Core i7-14700HX, GCC 15.2.0, CUDA 13.1.115,
RTX 4060 Laptop GPU (compute 8.9). Make and CMake CPU/CUDA builds both passed.
CMake Release test targets explicitly retain assertions. The CUDA build uses
a narrow compatibility preinclude for CUDA 13.1/glibc 2.43 math declarations;
it does not disable GNU/POSIX features needed by C++ threading.

## Correctness evidence

| Area | Checks | Outcome |
|---|---|---|
| CPU primitives | Exact set interning, trailing-zero normalization, unordered split deduplication, binary/polytomy brute-force triplet enumeration, repeated multicopy-root observations and >64-bit scores | Pass |
| Parser and workers | Quoted labels, nested comments, event tags, malformed Newick rejection, nested jobs, 1/2/4-thread reconfiguration, worker exceptions and pool recovery | Pass |
| DISCO and completion | Global/strict-lineage/duplication scopes, nested cuts, original-input immutability, exact triplet matrix values, anchor ranks and equal-distance ties | Pass |
| Raw Java S4 comparison | Nested fixture plus randomized 8/17/70-species families at 1 and 4 workers; scope masks, component trees, similarities, anchor orders, completed trees and UPGMA | Pass |
| Main CLI | 23 accepted inference cases on CPU **and** CUDA, plus 3 score-only, 2 taxa-extraction and 5 rejected configurations | 33 cases, 0 failures |
| Independent flags | Cross-tree on/off, exhaustive on/off, both together, `--search-mode` alias, explicit off override, pruning, hash seed count and compatibility selectors | Pass |
| Utility/diagnostic CLI | Native S1 matrix/UPGMA output versus Java, tag-only/mapping output, inference mapping rejection, log/weight dumps, score-only CUDA, input/hard-link/derived-output collision protection, legacy consensus reference bridge | 11 groups, pass |
| s3 above cutoff | 101/137/200 species × 1/4 rounds × 1/4 workers against Java S6; exact score, rooted topology and every backbone/final scored-split count | 12 CPU cases, pass |
| Cutoff/scale | 100, 101 and 2,000 species with one guide round/four workers against Java; 100 dispatches to S4, 101 uses S6 | Pass |
| s3 CUDA | 101/200/2,000 species; four-round cross-tree run at 200 species; non-default signed seed `-17` at 137 species | Pass |
| Placement/NNI oracles | Insertion deltas versus whole-tree rescoring, incremental colour support versus direct triplets, narrow/wide colour counts, one-pass group matrices versus explicit restrictions | Pass |
| CUDA weights | CPU parity across disjoint colourings, polytomies, multicopy observations, frequency aggregation, automatic/manual/disabled batching and forced 128-bit | Pass |
| CUDA overflow | Exact score `4294924345327050000000000`, exceeding unsigned 64 bits | Pass |
| CUDA similarity/focus | Exact matrix values, word boundaries 0/63/64/127/128/129/200, unsorted selected species, absent species, cache reuse/replacement and memory-limited nonresident staging | Pass |
| CUDA cross-tree | Exact subset/residual verification, bounded output tiles and deterministic transition order versus CPU | Pass |
| Sanitizers | AddressSanitizer + UndefinedBehaviorSanitizer CPU core suite; S6 algorithm suite also checked during development | No reported errors; leak detection disabled in this environment |

The main end-to-end checks compare **rooted topology**, not merely unrooted RF;
also exact final/objective scores, candidate clade sets and reachable scored
split counts. s3 compares every backbone weight call separately from its final
weight call. A topology match alone would not detect a changed candidate pool.

Compact interned sets intentionally replace randomized Java correctness keys.
Java-compatible insertion order, UPGMA ties, nearest-anchor ties, RNG and event
tags were retained where they affect output. In particular, synthetic completion
joins are admitted by S4 candidate streaming but retain their untagged status
when the S6 backbone path applies Java's event-sensitive filtering.

## Full real-input replay

The complete, species-mapped estimated input for `sim200_dup1_loss1`, replicate
01, contains 1,000 families and 201 observed labels (including the simulator's
outgroup). All three native modes match fresh Java S1/S4/S6 in:

- rooted output topology and exact final triplet score;
- complete candidate clade set;
- scored splits in every backbone/final weight call.

| C++ / Java mode | Exact final score | Scored splits |
|---|---:|---|
| s1 / S1 | 198,994,798 | 10,155 |
| s2 / S4 | 433,588,088 | 57,513 |
| s3 / S6 | 433,606,852 | Backbones: 5,708 / 5,803 / 5,793 / 5,860; final: 211 |

| Mode | Java time, s | C++ time, s | Java peak RSS, MiB | C++ peak RSS, MiB |
|---|---:|---:|---:|---:|
| s1 / S1 | 9.75 | 4.13 | 643.9 | 136.6 |
| s2 / S4 | 16.63 | 5.23 | 690.4 | 238.5 |
| s3 / S6 | 10.86 | 5.93 | 747.1 | 168.1 |

Resource measurements are stored in [the real-input results](validation/real-r1/results.json)
with commands, logs, trees, cluster dumps and GNU time reports alongside them.
They include preprocessing/rooting/tagging and inference, but exclude compilation
and input preparation. The harness launches exactly one inference at a time.
Four CPU workers and strict GPU execution were used for both implementations;
the Java reference used `-Xmx8g`. This is a single-replicate replay, not a
multi-replicate performance claim or evidence that JNI removal alone caused
the improvement.

Do not use the original copy-ID-labeled `est_g_trees.trees` directly for this
comparison. As in the existing benchmark, the input must use species labels.
Otherwise both implementations interpret thousands of copy IDs as distinct
species and can correctly agree on a biologically unintended zero-score tree.

## Reproduction and saved results

### Paired benchmark, 2026-11-27

The follow-up benchmark completed C++ s2/s3 and fresh Java S4/S6 on estimated
`sim200_dup1_loss1` replicates 01–10, sequentially on this host with 28 workers
and strict GPU execution (Java `-Xmx8g`). All 20 paired checks match rooted
topology, exact final score, every backbone/final scored-split count, candidate
count and RF. Candidate identities and individual weights were not dumped in
these timed runs; the earlier correctness tests above check those separately.

| Mode | Mean RF | Mean wall time, s | Mean peak RSS, MiB | Mean sampled GPU peak, MiB |
|---|---:|---:|---:|---:|
| C++ s2 | 7.1212% | 5.10 | 230.0 | 110.0 |
| Java S4 | 7.1212% | 14.80 | 638.9 | 115.8 |
| C++ s3 | 7.1212% | 5.87 | 167.3 | 101.4 |
| Java S6 | 7.1212% | 11.13 | 751.4 | 122.4 |

C++ s2 and s3 both completed the full 2,001-label/1,000-family R1 input.
s2 obtained RF 300/3,996 (7.5075%) in 688.86 s wall with 1,371.9 MiB peak RSS,
486 MiB sampled GPU peak and 576,617 final scored splits. s3 obtained RF
294/3,996 (7.3574%) in 120.64 s wall with 1,191.0 MiB peak RSS, 210 MiB
sampled GPU peak and 2,031 final scored splits. s3's rooted tree, exact score
(770415543956), candidate count and all four backbone/final weight-call split
counts match the archived local duplication-scope subset-local Java S6 run.
s2's rooted tree and exact score (770400631020) match the archived Java S4 run.
The user stopped the attempted fresh large Java S4 rerun; the saved summary
keeps archived Java measurements separate from the fresh C++ results.

Timing includes preprocessing/rooting/tagging and inference, but excludes
compilation, input preparation and comparison checks. GPU peaks are
process-attributed samples, hence lower bounds, not exact allocation maxima.
See [the complete measurements](validation/paired-s2-s3-20261127/SUMMARY.md),
[per-run CSV](validation/paired-s2-s3-20261127/results.csv) and
[parity checks](validation/paired-s2-s3-20261127/parity.json). Dataset-local
copies are also saved under each dataset's `stelar-cpp-java-s2-s3-20261127/`.

### Reproduction commands

All commands below run from the repository root:

```bash
make -C cpp -j4 test
make -C cpp -j4 test-gpu CUDA_ARCH=sm_89

javac -sourcepath src -d cpp/validation/java-reference cpp/test/JavaS4Reference.java
python3 cpp/test/check_s4_reference.py cpp/build/test_s4 cpp/validation/java-reference

python3 cpp/test/parity.py --native cpp/bin/stelar-pro-cpp-cpu \
  --gpu cpp/bin/stelar-pro-cpp --output cpp/validation/cli
python3 cpp/test/check_cli_utilities.py --native cpp/bin/stelar-pro-cpp \
  --java-classes cpp/validation/cli/java-classes --work cpp/validation/utilities --gpu

python3 cpp/test/check_s6_reference.py --native cpp/bin/stelar-pro-cpp-cpu \
  --java-classes cpp/validation/cli/java-classes --work cpp/validation/s3-cpu
python3 cpp/test/check_s6_reference.py --native cpp/bin/stelar-pro-cpp \
  --java-classes cpp/validation/cli/java-classes --work cpp/validation/s3-boundaries \
  --gpu --taxa 100 101 2000 --rounds 1 --threads 4
python3 cpp/test/check_s6_reference.py --native cpp/bin/stelar-pro-cpp \
  --java-classes cpp/validation/cli/java-classes --work cpp/validation/s3-cross \
  --gpu --cross-tree --taxa 200 --rounds 4 --threads 4
python3 cpp/test/check_s6_reference.py --native cpp/bin/stelar-pro-cpp \
  --java-classes cpp/validation/cli/java-classes --work cpp/validation/s3-seeded \
  --gpu --taxa 137 --rounds 4 --threads 4 --seed -17

python3 cpp/test/check_dataset_reference.py \
  --input ../data/sim200_500/sim200_dup1_loss1/stelar-astral-first10-20261020/01/input_species_labels.tre \
  --native cpp/bin/stelar-pro-cpp --java-classes cpp/validation/cli/java-classes \
  --output cpp/validation/real-r1 --gpu
```

Main saved CLI results: [parity JSON](validation/cli/results.json),
[utility/diagnostic JSON](validation/utilities/results.json).
Additional saved s3 evidence: [CPU rounds/workers](validation/s3-cpu/parity.json),
[cutoff and 2,000 species](validation/s3-boundaries/parity.json),
[CUDA cross-tree](validation/s3-cross/parity.json),
[non-default seed](validation/s3-seeded/parity.json).
Build products and raw test evidence are ignored by Git; the source fixtures,
harnesses and this validation record are retained.

## Limits and explicit compatibility decisions

This validation is broad, not a proof over arbitrary inputs, hardware or all
possible combinations of flags. The ten-replicate paired performance study
above is complete; both native modes finished the full 2,000-species/1,000-family
R1 input, while a fresh large Java comparison was stopped at the user's request.
The separate 2,000-species synthetic test is an integration/scale check with
12 families.
Large candidate spaces still require substantial set/index storage and weight
work (bitsets in I1, shared indexes and tuples in I2).

See [README.md](README.md#options-and-compatibility) for the native exact-score
policy, diagnostic TSV formats, dormant legacy selectors and the explicitly
Java-backed consensus-only verifier. Normal native inference needs Python and
the existing ASTRAL-Pro rooting executable, but no Java runtime or JNI library.

## 2026-12-08: aggregate triplet placement in S3

Production S3 and its partition-DP alternative now use aggregate triplet edge
scoring. CPU placement uses incremental colour counts and a heavy/light
backbone traversal. CUDA uses sparse backbone ranks, bounded child-count tiles
and exact 128-bit reductions. Returned scores occupy O(backbone size) per query;
the production partition-tree step remains UPGMA. The alternative retains its
existing partition-DP construction. I1/I2, flags, edge order, RNG tie draws and
the triplet objective are preserved.

Executed validation:

- Core, indexed-set, S4, S3 and new placement CPU oracles passed.
- Every node's three aggregate scores, chosen edge and RNG state matched the
  previous pair-table oracle on randomized multicopy/polytomy fixtures in I1/I2.
- CUDA matched CPU on those fixtures and on a 65-species backbone under a
  1 MiB device cap with query batches changing from 1 to 600 to 3. Both CPU
  and CUDA also passed an independent closed-form aggregate-score case that
  exceeds 64 bits, exercising the two-limb reductions.
- The frozen implementation matched 32 CPU and 48 CPU/CUDA fixture comparisons,
  including worker counts, cross-tree construction and the small-input fallback.
- Both CPU and CUDA alternative-build tests passed, including unchanged
  backbone/placement behavior and independent restricted-partition DP oracles.
- Fresh sequential strict-CUDA I2 runs on estimated sim200_dup1_loss1 replicates
  01–10 and 2000-taxon R1 matched the frozen executable in rooted output topology,
  exact score, every weight-call split count, candidate count and RF (11/11).
  Together with the historical controls, all 33 recorded comparisons passed.

The final CUDA count tile targets 64 MiB, subject to the configured overall cap;
one oversized row is allowed when it fits that cap. The CPU's 256 MiB state
estimate is a worker-allocation target, not a process RSS limit. Placement
workspaces are released before group construction and NNI. The normal and
alternative CPU/CUDA executables have been rebuilt.

[Fresh benchmark summary](validation/s3-placement-dp-20261208/benchmark/SUMMARY.md),
[per-replicate results](validation/s3-placement-dp-20261208/benchmark/results.csv),
[fixture comparisons](validation/s3-placement-dp-20261208/cuda-fixture-parity/results.json).
Compilation, input preparation and correctness checks were outside timing;
only one inference ran at a time. Peak GPU figures are process-attributed
samples rather than exact allocation maxima.
