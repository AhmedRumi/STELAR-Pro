# STELAR-Pro C++17

Separate native implementation of the three retained production search modes.
The Java sources, Java launchers and original JNI sources are unchanged.
The current temporary executables also link the indexed core and forward the
intersection selector. CPU and CUDA inference
are implemented here, not by
launching Java.

| C++ option | Java reference | Candidate construction |
|---|---|---|
| `--search-space s1` | S1 | Original speciation-rooted candidates and local transitions |
| `--search-space s2` | S4 | Strict-lineage DISCO completion, triplet similarity and UPGMA; no S1 or cross-tree transitions by default |
| `--search-space s3` | S6 | Subset-local, duplication-scope DISCO backbones, triplet placements, group UPGMA and triplet NNI; four guides by default |

`s3` dispatches to the complete `s2` pipeline at **100 or fewer species**.
The overall CLI default remains `s1`. Java S2/S3/S5 and experimental completion
variants were not brought into production under other names.

All three modes now accept `--intersection I1|I2`, independently of search mode:
**I2 is the default**. I2 uses Java-style subtree tuples and shared sparse
occurrence indexes with duplicate-aware binary-search intersections. I1 keeps
the original native interned-bitset/popcount backend. The selector also applies
to fixed-tree scoring, s3 backbone DPs and focused placement support. The selected
strategy is written to the log and output `.stats.json`; Java is unchanged.

Binary, scalar-range I2 CUDA weight calls in all three modes share a compact
direct `tree × species` occurrence-row representation. Intersections scan the
smaller interval; single occurrences are checked inline, while multicopy rows
use a lower-bound search in their occurrence vector. Large calls use one GPU
thread per candidate. Calls below 8192 candidates, including S3's final DP,
instead use one GPU block per candidate with parallel observation scans. Candidate
hashing, rooted partitions and the triplet objective are unchanged.
Multifurcating partitions, composite/complement ranges, or compact data that
exceed the CUDA memory budget retain the existing exact CUDA kernel; CPU and
I1 paths are unchanged. The four temporary alternatives below link this same
backend after rebuilding.

The four current temporary alternatives also accept `--intersection I1|I2`,
with **I2 as their default**, in both CPU and CUDA executables:

| Temporary alternative | Executable under `cpp/temporary-builds/` |
|---|---|
| Duplication-scope s2 | `s2-duplication-scope/bin/stelar-pro-cpp-s2-duplication` |
| Guide-bounded s2 | `s2-guide-topdown/bin/stelar-pro-cpp-s2-guide-bounded` |
| Top-down s2 | `s2-guide-topdown/bin/stelar-pro-cpp-s2-top-down` |
| Partition-DP s3 | `s3-partition-dp/bin/stelar-pro-cpp-s3-partition-dp` |

Append `-cpu` for each CPU-only executable. For partition-DP s3, the selector
applies to every backbone, partition and final weight call, including optional
CUDA cross-tree construction. Build all current alternatives from the repository
root with:

```sh
make -C cpp/temporary-builds/s2-duplication-scope -j4 cpu gpu
make -C cpp/temporary-builds/s2-guide-topdown -j4 cpu gpu
make -C cpp/temporary-builds/s3-partition-dp -j4 cpu gpu
```

The standard paths were rebuilt and checked on 2026-11-30. Previous executables
are retained under `cpp/validation/temporary-intersections-rollout-20261130/previous-bin/`.
Those historical copies retain their original CLI/defaults.

## Build and run

From the repository root, using GCC/Clang with C++17 and POSIX threads:

```bash
make -C cpp -j4 cpu
make -C cpp -j4 gpu CUDA_ARCH=sm_89

cpp/bin/stelar-pro-cpp-cpu -i genes.trees -o species.tree --search-space s2 --cpu -t 28
cpp/bin/stelar-pro-cpp -i genes.trees -o species.tree --search-space s3 --gpu-strict -t 28
cpp/bin/stelar-pro-cpp -i genes.trees -o species.tree --search-space s2 --intersection I2 --cross-tree-splits --gpu-strict -t 28
cpp/bin/stelar-pro-cpp -i genes.trees -o species.tree --search-space s2 --intersection I1 --gpu-strict -t 28
```

The CUDA build defaults to `/usr/local/cuda/bin/nvcc`; set `NVCC` to override it.
Without `CUDA_ARCH`, Make uses `all-major` for a portable multi-architecture
build. `sm_89` above is the GPU tested on this machine, not a requirement for all
users. Clean/rebuild when changing architecture or compiler flags.

S3 placement now builds a sparse plan for each fixed backbone. Each original
partition is projected to its observed backbone species; only the branching
vertices of that induced tree receive triplet contributions. Shared partition
counts and child corrections are cached once, then species query only their
original memberships. Empty backbone children still retain their query role.
CPU queries share the immutable plan across workers; CUDA batches sparse jobs
and accumulates exact 128-bit scores. The final edge DP and its tie order are
unchanged. Plan construction uses a 256 MiB host quota; optional constant-time
query lookup arrays have a separate 32 MiB admission cap. Device allocations
respect the existing treewalk VRAM cap. Oversized plans retain the exact bounded
aggregate/incremental fallback. CUDA backbones below 64 species use the existing
aggregate kernel because sparse setup cost dominated the measured small runs.
No new flag is needed. These changes are inherited by partition-DP S3 too.
The [validation and GPU comparison](validation/s3-sparse-placement-20261209/README.md)
records exact parity checks and the measured time/RAM tradeoff.

CMake 3.24 or newer is also supported:

```bash
cmake -S cpp -B cpp/build/cmake-cpu -DSTELAR_CUDA=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build cpp/build/cmake-cpu -j4
ctest --test-dir cpp/build/cmake-cpu --output-on-failure

cmake -S cpp -B cpp/build/cmake-gpu -DSTELAR_CUDA=ON -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CUDA_COMPILER=/usr/local/cuda/bin/nvcc -DCMAKE_CUDA_ARCHITECTURES=89
cmake --build cpp/build/cmake-gpu -j4
ctest --test-dir cpp/build/cmake-gpu --output-on-failure
```

Both Make executables have been built locally. The CPU executable has no CUDA
dependency. `--auto` chooses CUDA when available; `--gpu` permits CPU fallback;
`--gpu-strict` fails on unavailable CUDA or a failing CUDA operation. Some small
matrices and NNI deliberately remain on CPU even in strict GPU mode.

### Existing preprocessing dependencies

Normal `s2` and `s3` stream independent families through a bounded C++ resolver
and an ASTRAL-Pro-compatible root/tag dynamic program. Resolution preserves
the Python resolver's exact FIFO fold, labels and lengths. Root/tag candidates,
scores, the default seed 233, and cross-family random tie choices match the
local ASTRAL-Pro3 backend. Family computation is parallel; random draws and
output are finalized in input order. Raw-family indexes and species sets are
released before the scoring forest is parsed. No Java sources are changed.

At most `min(32, --threads)` workers are used here, with a fixed 256 MiB
**estimated family-work admission budget**, not one such budget per worker.
The estimate deliberately overcounts species by using the number of leaves.
An individual oversized family runs alone; the budget is not a hard limit on
that family's RAM or total-process RSS. Work batches retain at most 32 families
(plus one raw-text streaming lookahead),
unchanged from the former eight-worker maximum. More workers do not expand
the admission budget or buffered-family limit. The log reports the peak
admitted parallel families, which can be lower than the requested workers.
Small fixed-size batches and immediate
disposal avoid keeping a whole extra forest or spawning many backend processes.
This path is shared by the alternative `s2` completion-scope builds and
partition-DP `s3` build.

`s1`, tag-only/scoring utilities, and explicit non-default root/tag backend
overrides retain the repository's Python/ASTRAL subprocess path. Keep the
repository alongside the executable; the build records its source location.
Set `STELAR_PRO_HOME` after relocating the repository. Backend overrides are
`--astral-pro-executable`, `STELAR_PRO_EXECUTABLE` and `STELAR_PRO_PYTHON`.
No JDK is needed for normal native inference.

Native `s3` and its partition-DP alternative allow up to
`20 + floor(sqrt(n) * log2(n))` improving rooted-NNI moves **per full guide**, stopping
earlier if no improving move is found. Up to 16 CPU workers evaluate independent
NNI locations; four guides mean at most four times that many accepted moves.
This is not a limit on how many local alternatives are scored. Native streaming
and parallel preprocessing are retained. The default UPGMA partition recipe
and GPU placement objective are unchanged. The <=100-species `s2` fallback
performs no guide NNI.

The default S3 GPU placement budget has no fixed 512 MiB ceiling: it uses
currently free VRAM, reserving 2% for CUDA/runtime overhead. An explicit
`--gpu-treewalk-vram-cap-mb N` still sets a smaller ceiling; `0` means no fixed
ceiling. `--gpu-vram-occupancy-factor` can lower the fraction if the GPU is shared.
GPU similarity construction also has no fixed 512 MiB ceiling by default. It
stages DISCO trees in batches using currently free VRAM and reserves 2% for
CUDA/runtime overhead. `--gpu-sim-vram-cap-mb N` sets an optional smaller
ceiling; `0` means no fixed ceiling. Similarity output is still tiled, so this
does not allocate all free VRAM at once. A similarity CUDA memory exhaustion
now stops the run rather than silently triggering a CPU fallback. `--gpu-strict`
also makes other CUDA failures fatal.

**Input labels denote species.** Do not feed simulated copy identifiers such
as `61_12_0` as distinct species if the intended species is `61`. Use the same
species-mapped input as the previous experiments. As in Java, `--gene-species-map`
is available for tag-only output; direct mapping ingestion for inference/scoring
is rejected. Native parsing intentionally does not guess which
underscores belong to a species name. Branch lengths are ignored by the
triplet objective. Quoted labels and nested Newick comments are supported.

## Options and compatibility

Run `cpp/bin/stelar-pro-cpp --help` for the full accepted list. Principal flags:

| Group | Options |
|---|---|
| Compute | `--cpu`, `--gpu`, `--auto`, `--gpu-strict`, `-t` / `--threads` |
| Intersection/storage | `--intersection I1\|I2` (default I2); orthogonal to s1/s2/s3 |
| Independent cross-tree override | `--cross-tree-splits`, `--no-cross-tree-splits`, `--search-mode local\|full` |
| Exhaustive s2 | `--exhaustive`: add S1 and complete DISCO components globally; usable with or without cross-tree splits |
| s3 | `--s3-rounds`, `--s3-seed`; old `--s6-rounds` / `--s6-seed` aliases retained |
| Scoring/restriction | `-c` / `--score-species-tree`, `--taxa-file`, `--prune-search-space`, `--no-prune-search-space` |
| Utilities | `-T` / `--tag-only`, `--extract-taxa`, `--taxa-set union\|intersection`, `--diagnose` |
| GPU memory/batching | `--gpu-batch-size`, `--gpu-batches`, `--no-gpu-batch`, `--gpu-vram-occupancy-factor`, `--gpu-vram-control-factor`, `--gpu-treewalk-vram-cap-mb`, `--gpu-sim-vram-cap-mb`, `--gpu-dist-tile-size` |
| GPU reporting/cross-tree output | `--gpu-progress-interval`, `--gpu-dp-state-space-construction-output-cap`, `--gpu-dp-state-space-progress-time-interval`, `--gpu-dp-state-space-progress-max-steps` |
| Output/debugging | `--log-file`, `--dump-clusters`, `--dump-completed-gene-trees`, `--verify-parse`, `--verify-hash`, `--verify-clusters`, `--verify-partitions`, `--verify-dp`, `--verify-weights`, matrix/UPGMA verifiers, verbosity/quiet flags |

As in the selected Java modes, cross-tree transitions are not enabled for s1;
`--exhaustive` belongs to s2. Search overrides are independent of the placement
of `--search-space` on the command line; the last explicit cross-tree override
wins. Only one outer search pass is supported. Removed S6 aliases
`--subsetlocal` and `--s6-no-upgma-candidate` remain removed.

Compatibility details that should not be mistaken for new algorithms:

- `--completion-method distance` and Step-B settings remain accepted legacy
  selectors; they do not replace the selected modes' active triplet pipeline.
- `--seeds` is retained as a compatibility setting. Native set equality checks exact species membership;
  hash collisions cannot merge different candidate sets. I2 builds distinct-species
  sum/XOR fingerprints by small-to-large occurrence-bag merging and verifies
  equality through the source indexes; I1 verifies its exact species masks.
- Native accumulation is exact: CPU uses unsigned 128-bit scores; CUDA chooses
  safe 64-bit or two-limb 128-bit accumulation. `--large-n-score-type int128`
  forces the wide CUDA path. `double` is accepted, with an explicit notice,
  but does **not** introduce approximate floating-point scores in this port.
- `--rooted`, `--keep-polytomy-during-inference`, scoring and output restriction
  flags are retained. Unsupported unrooted/anchored, autocomplete and consensus
  enrichment combinations still produce errors instead of changing the model.
- `--xms`, `--xmx`, `--no-build` and `--no-notify` are accepted launcher
  compatibility options; they do not configure a native allocator or JVM.
- Native hash/cluster/partition/DP/weight dumps use exact-set TSV schemas, not
  Java object/hash serialization. Weights are written to `<output>.weights.tsv`.
  s2 completed-tree dumps stream in component order without retaining graphs.
  I2 keeps only the shared ordering/occurrence indexes needed by novel canonical
  tuples; retaining a tuple does not retain its source node graph.
- S1 distance/similarity/UPGMA diagnostics match the Java CPU text format.
  s2 diagnostics expose its DISCO triplet matrix; s3's matrix diagnostic shows
  observed DISCO evidence, **not** a global matrix used by its subset-local
  search. Distance-only diagnostics run on CPU.
- `--verify-greedy-consensus` preserves the original, consensus-only verifier
  by compiling/running the unchanged Java reference in a private temporary
  directory. It needs a JDK and is explicitly announced. It does not add
  consensus to native inference; no Java or JNI is used by s1/s2/s3 inference.
- `--tagged-input` is an additional diagnostic-only shortcut for already
  rooted/event-tagged trees; ordinary datasets should use normal preprocessing.

Inference writes a tree and `<output>.stats.json` with candidates, scored
splits, original partitions, exact scores, elapsed time and peak process RSS.
RSS in this JSON is the native process's high-water mark, not a sum of all
subprocesses. Use `/usr/bin/time -v` for whole-command resource comparisons.
Input/output aliases, hard links and derived-artifact collisions are rejected.

## Memory and parallelism

- Trees are flat node arrays (28-byte nodes here), child/sibling indices and
  leaf orderings. Raw DISCO components do not allocate a global-sized position
  map or CSR index per component. Scopes are trimmed missing-species bitsets.
- Exact species sets use open-addressed interning. I1 stores trimmed word masks
  in a shared arena. I2 stores `(source, lo, hi, complement, distinct-count)`
  tuples, with optional range lists and shared immutable leaf/occurrence indexes.
  Taxon rows exist only for species observed in an exemplar, not every global
  species. Small-to-large temporary count bags release donors as they merge.
  Candidate transitions are 12-byte ID triples with compact deduplication and
  CSR dependencies. There is no persistent per-clade bitset in I2; existing DISCO
  missing-scope masks are independent of the selected scoring representation.
- Original rooted/tagged genes alone supply scoring observations. Identical
  observed partitions retain their frequency; identical candidates score once.
- s3 constructs those original observations once and shares them between
  placement/NNI support and final DP. Independent families are restricted and
  prepared on bounded workers; canonical insertion still follows input order.
  Construction-only hash tables are freed after their last consumer, while
  immutable membership indexes survive through scoring and reconstruction.
- Independent families, pair-owned matrix rows, completion batches and CPU
  split scores use a persistent bounded worker pool. Nested work uses a serial
  inner path; exceptions propagate to the caller without pool starvation.
- s2 completes bounded component batches, interns their candidates and destroys
  their node arrays immediately. No completed-tree exemplar forest survives.
- s3 reuses its compact **uncompleted** DISCO pool across rounds. Backbone
  candidates include synthetic completion joins, using the same proposal-node
  rule as s2. After constructing observed similarity, it completes 64–256
  restricted components at a time, extracts candidates and releases their node
  graphs. Backbone temporaries die before placements. Partition matrices
  accumulate directly in one component traversal, without materializing every
  restricted group tree. Independent partition UPGMAs use private trees and
  bounded workers, then attach in deterministic edge order. Each source matrix
  is freed when its tree is built. The worker count uses a conservative 256 MiB
  aggregate scratch estimate; a single oversized group is still allowed to run.
  All guide-support state dies before final inference.
- Similarity uses a packed double triangle. Completion ranks currently use
  32-bit IDs (4n² bytes), not Java's narrower rank representation. This is an
  explicit remaining memory opportunity at very large n.
- CUDA owns all buffers through RAII. I1 uploads packed species masks; I2 uploads
  shared source orderings, sparse position rows and range descriptors, not masks.
  Both use one cooperative block per split with parallel partition reduction and
  exact 64/128-bit arithmetic. Weight calls stage oversized observation forests
  and candidate inputs within memory budgets. No split-by-partition result matrix is
  allocated. Optional cross-tree construction also runs on CUDA in GPU mode
  for both I1 and I2, including s3 backbone calls. I2 uses size-binned residual
  sum/XOR hash lookup followed by exact indexed subset/disjoint checks, without
  bitset conversion. Its GPU output tiles obey the configured cap even when it
  holds only one transition; sorted host merging preserves CPU insertion order.
  Explicit CPU mode uses the indexed CPU constructor. GPU errors fall back only
  in non-strict mode; `--gpu-strict` reports the failure instead.
  Cross-tree canonical keys and their shared indexed forest must fit the checked
  resident-device budget; the full transition output is never allocated on GPU.
- Fixed-backbone s3 placement uses an exact triplet colour-count traversal,
  following ASTRAL-Pro3's aggregate-scoring approach. It returns three totals
  per internal node instead of two backbone-size-squared pair tables per taxon.
  The CPU visits light children first and retains heavy-child counts, giving
  O(m log m) species recolours for an m-species backbone; each membership change
  updates the triplet totals in constant time. Independent queries share the
  immutable distinct-species CSR and use at most 256 MiB of estimated colour
  states (one oversized state is allowed). CUDA caches sparse backbone DFS
  ranks per original child set and sums child-group counts with exact 128-bit
  cooperative reductions. Child-by-node count tiles and small full caches use
  a 64 MiB target (one child-count row can exceed it). Up to 512 queries share a batch, subject to a
  16 MiB host result target and the configured device cap. Output is O(m) per
  taxon. Neither I1 nor I2 builds a global species-pair or triplet tensor for
  placement. Results and tie RNG draws are committed in original taxon order.
  Placement workspaces are freed before partition UPGMA and NNI. The previous
  pair-table implementation remains an independent test oracle.
  I1 CUDA cross-tree lookup confirms exact subset/residual masks;
  I2 verifies the same set relation through occurrence indexes.
  CUDA allocations, launches and copies are checked; buffers are released by
  their owning operation/state destructor.

Weight complexity still depends on candidate count and observed partitions.
I1 additionally scans bitset word widths; I2 scans the smaller occurrence range
and searches the other set's species-position rows, suppressing repeated copies.
I2 is a representation/algorithm choice, not a promise to beat I1 on every input.
Removing JNI alone cannot guarantee a speedup on every dataset.
See [VALIDATION.md](VALIDATION.md) for measured evidence and current limits.

## Tests

```bash
make -C cpp -j4 test
make -C cpp -j4 test-gpu CUDA_ARCH=sm_89
python3 cpp/test/parity.py --native cpp/bin/stelar-pro-cpp-cpu \
  --gpu cpp/bin/stelar-pro-cpp --output cpp/validation/cli
# Also exercise the unchanged Java reference's actual GPU paths:
python3 cpp/test/parity.py --native cpp/bin/stelar-pro-cpp-cpu \
  --gpu cpp/bin/stelar-pro-cpp --java-gpu --output cpp/validation/java-gpu
python3 cpp/test/check_intersection_cli.py --native cpp/bin/stelar-pro-cpp-cpu \
  --gpu cpp/bin/stelar-pro-cpp --output cpp/validation/intersections
python3 cpp/test/check_cli_utilities.py --native cpp/bin/stelar-pro-cpp \
  --java-classes cpp/validation/cli/java-classes --work cpp/validation/utilities --gpu
# Requires the frozen completion-corrected reference retained by this task:
python3 cpp/test/check_s3_optimized_reference.py \
  --reference cpp/validation/s3-optimizations-20261201/before/bin/stelar-corrected-cpu \
  --native cpp/bin/stelar-pro-cpp-cpu --gpu cpp/bin/stelar-pro-cpp \
  --output cpp/validation/s3-corrected
```

Java comparison helpers compile into test output directories, never over the
production Java build. Test fixtures, commands, logs and JSON results are
retained by the integration harnesses. Executables and generated validation
artifacts are local build products and excluded from Git.

The [validation record](VALIDATION.md) separates indexed-backend correctness
checks from historical I1 performance measurements. The completion-node fix
deliberately changes native s3's candidate construction; compare subsequent
optimizations against the completion-corrected reference, not unchanged Java
S6 where this earlier filtering differs. I2 is not claimed to be faster than
I1 on every dataset.
