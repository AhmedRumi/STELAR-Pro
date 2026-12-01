# S4 and S6: production defaults, parallelism, and memory audit

Reviewed against the source on 2026-11-19. The changes in this task promote the
tested S6 variant and preserve the previous S6. The performance opportunities
below are proposals; they have not been silently substituted into the algorithm.

The phase descriptions below audit Java. For the current native equivalents
(C++ s2 = Java S4, C++ s3 = Java S6), see the
[2026-11-30 C++ update](#c-update-2026-11-30) at the end: several Java proposals
are already implemented in C++.

## Current choices and reproducibility

| Choice | Candidate construction | Final DP candidates | Scoring observations |
|---|---|---|---|
| `--search-space S4` | Strict lineage-scoped DISCO completion, one global triplet similarity matrix, UPGMA | Scoped completed DISCO clades/transitions and UPGMA; no S1 by default | Original rooted/tagged multicopy genes |
| `--search-space S6`, <=100 species | Runs the complete S4 path above | S4 candidates | Original rooted/tagged multicopy genes |
| `--search-space S6`, >100 species | Subset-local DISCO completion with duplication scope, triplet-DP backbones, triplet placements, local UPGMA partition trees, triplet NNI | Four rooted greedy guides by default; no standalone global UPGMA or S1 candidates | Original rooted/tagged multicopy genes; backbone DP uses their restrictions |
| Temporary **S6 without subset-local** | Previous strict-lineage global DISCO guide pool, shared global triplet matrix and UPGMA | Previous greedy guides plus global UPGMA by default | Same original-gene model |

For 100 or fewer distinct species, selecting S6 runs S4's complete triplet
similarity, lineage-scoped DISCO, UPGMA and final DP path. At 101 or more,
it runs the subset-local duplication-scope S6 path described below. The cutoff
uses the parsed species registry, not the number of gene copies. S6 guide-round
and seed options have no effect in the S4-sized branch.

The old `--subsetlocal` and `--s6-no-upgma-candidate` flags are removed. Above
100 species, S6 uses subset-local search and its final candidate list contains
only greedy guides. UPGMA is still used inside guide construction. Cross-tree
splits remain off by default.
S4 retains its existing `--exhaustive` option; its normal strict scope is unchanged.
The top-level search-space default remains S1; select S4 or S6 explicitly.

`--cross-tree-splits` is independent of S4's `--exhaustive`: it recombines
whichever candidate clusters the selected S4 source mode produced. For S6
above 100 species it applies to both the subset-backbone DP and the final
greedy-guide DP; at 100 or fewer species it applies to the selected S4 path.

For a component detached from duplication vertex v, new S6 saves
`observed species below v minus species remaining in the component`.
It computes the union bottom-up before applying any cuts. The residual top
component retains the original gene's observed species scope. The masks are
packed and trimmed; no per-node scope matrix is retained. Each younger
duplication uses its own observed union. There is no inherited top-down
completion scope and no restoration of species absent from the whole gene.

The previous S6's global guide preparation was removed from production
`S6S2BBGuideData`. Its jar, relevant pre-change source snapshots and launcher
are under [temporary-builds/s6-without-subset-local](../temporary-builds/s6-without-subset-local/README.md).
That launcher uses a frozen Java jar and the repository's native backends.

Validation: the new default was replayed on estimated-gene replicates 01–10 of
`sim200_dup1_loss1`. All ten match the saved `S6-subset-duplication` experiments
in unrooted output topology, exact final triplet score, and the number of
scored splits in **every** backbone/final weight call. An S4-strict control on
replicate 01 also matches all three checks. Scope tests check sister-locus
eligibility, exclusion of ancestral siblings and absent species, nested
duplications, word boundaries, input immutability and unchanged S4 scope.
The replay harness is [test/check_s6_promotion_parity.py](../test/check_s6_promotion_parity.py).
Saved evidence and the broader suite's unrelated missing-`dendropy` limitation
are in [the validation record](../temporary-builds/s6-promotion-validation-20261119/README.md).

## What the existing measurements establish

The following phase numbers come from the already completed, local 2000-taxon
R4 logs: S4 from 2026-11-19 and the promoted S6 variant from 2026-11-18.
These are reference measurements, not a new controlled speed experiment.
RAM is the process's live RSS sampled during the phase; it includes retained
objects from preceding phases. The RAM column is therefore **not** memory
allocated exclusively by that phase and must not be added across rows.

| Phase | S4 seconds | S4 peak RAM, MiB | S6 subset-local duplication seconds | S6 peak RAM, MiB |
|---|---:|---:|---:|---:|
| Parse tagged genes | 1.027 | 1,162 | 1.506 | 1,300 |
| Candidate/guide preparation, Phase 1b | 15.756 | 4,726 | 188.936 | 5,762 |
| Prefix hashing, Phase 2 | 0.049 | 4,726 | 0.029 | 4,395 |
| Candidate hashes/clusters, Phase 3 | 1.816 | 5,640 | 0.008 | 4,013 |
| Original child partitions, Phase 4 | 1.224 | 6,072 | 3.258 | 3,715 |
| Final local transitions, Phase 5 | 2.519 | 6,148 | 0.001 | 3,715 |
| Final weights, Phase 6 | 2,450.423 | 6,700 | 41.358 | 3,808 |
| Final inference, Phase 7 | 0.321 | 6,312 | 0.007 | 3,412 |

Common external resolution/rooting/tagging and between-phase work also belong
to total runtime; the table is not a complete decomposition of total elapsed
time. S6 Phase 1b includes its backbone weight calls and NNI. Its final weight
row does not include those earlier backbone calls.

S4 scored 601,946 final splits in this run. S6 scored 2,074 final splits, plus
four small backbone DP weight calls. This difference explains why their best
optimization targets differ: S4 is dominated by final GPU weights, whereas
the S6 construction phase accounts for much more of its total runtime.

## Phase-by-phase implementation

### 0–1. Preprocessing and original gene parsing

Both modes resolve/uniquify input through the Python preprocessor, then invoke
ASTRAL-Pro3 `-T` for rooting/tagging. `GeneTreeRooterTagger.run` launches one
external process and does not forward the configured Java `--threads` value.
Setting 28 Java threads consequently does not imply that this external stage
uses 28 workers. Afterward `TreeParser` parses individual tagged trees on the
shared fixed CPU pool, with independent output slots. CUDA is not used here.

Each original `Tree` retains its node graph, species ordering, a representative
`positionMap`, and a CSR index of **all** positions of each species. The latter
is necessary for duplicate-invariant range membership. Original trees remain
available for weight scoring. Temporary resolved/tagged files are removed in
`Main`'s `finally` block.

Opportunities: time the external steps separately; parallelize independent
families in bounded chunks if rooting/tagging semantics and deterministic
output order can be preserved. Avoid parsing the whole input repeatedly for
S6 backbones by restricting the original in-memory gene forest while preserving
event tags exactly. Keep a parity test for restrictions before replacing the
current parser-based restriction.

Code: [Main](../src/stelarx/Main.java),
[GeneTreeRooterTagger](../src/stelarx/pro/GeneTreeRooterTagger.java),
[TreeParser](../src/stelarx/tree/TreeParser.java),
[Tree](../src/stelarx/tree/Tree.java),
[TaxonPositionIndex](../src/stelarx/tree/TaxonPositionIndex.java).

### 1b-A. DISCO decomposition and scope storage

`DiscoDecomposer.decomposeAll` currently visits gene families sequentially.
Within one copied family, a bottom-up walk merges smaller species sets into
larger sets and removes consumed child entries from the live map. Cut decisions
and scope masks are saved before cuts mutate the topology. Unary duplication
nodes are suppressed, and components below four observed leaves are filtered
as before. The input scoring tree is never cut.

Working set merges are transient. Only component masks survive; mask storage
is at most O(D ceil(n/64)) words for D retained components, with empty/trailing
words removed. However, the retained components are still full `Tree` objects:
each has an O(n) representative map **and** O(n) CSR offsets, even if it has
very few leaves. S4 retains this pool through similarity construction and
then releases batches; S6 retains the uncompleted pool across its four rounds.
S6 must retain or compact it because each round restricts it differently.

Opportunities: parallelize independent families with a bounded number of
workers, save each family's output in its original slot, then assign final
indices in input order. Unbounded parallel decomposition would multiply live
copies and transient sets. The largest memory opportunity is a lighter raw
DISCO component representation: topology, observed taxon list and missing
mask, with dense indexes created only when a component is restricted/consumed.
At n=2,001, 65,942 components' two dense n-sized integer indexes alone imply
about 1.0 GiB of payload; this arithmetic excludes nodes and leaf arrays.

Code: [DiscoDecomposer](../src/stelarx/pro/DiscoDecomposer.java),
[S6S2BBGuideData.prepare](../src/stelarx/pro/S6S2BBGuideData.java).

### 1b-B. Triplet similarity and completion anchors

S4 uses one matrix over all species. For a rooted single-copy component t with
k leaves, pair (a,b) contributes numerator `k - size(LCA_t(a,b))` and
denominator `k - 2` when both species are present. Summing these counts before
normalization gives the triplet sister-frequency similarity. No triplet tensor
is constructed. S6 applies the same calculation to each restricted backbone
or partition group, using only observed component topology as matrix evidence.

CPU tour/RMQ construction is parallel over components within bounded batches.
CPU accumulation is parallel over pair-owning rows; each worker writes distinct
cells. CUDA assigns taxon pairs to threads, loops over batched tree data, and
uses tiled matrix outputs. Compact versus wide blocked RMQ prevents narrow
index overflow. Java flattening and tour buffers are bounded by host batches;
native device buffers and pinned tile output are freed when their JNI call
returns. Contributions are normalized after all batches.

`SimilarityMatrix` stores symmetric pairs in segmented double triangles:
about 8n² bytes while numerator and denominator coexist, and 4n² afterward.
The denominator reference is dropped at normalization. `SortedRowsBuilder`
sorts rows on CPU workers using reusable per-worker primitive scratch.
Anchor ranks occupy 2n² bytes up to 65,536 taxa and 4n² above that.
The matrix is consumed in place by UPGMA when it has no later readers.

In S6, matrices below 64 taxa use the CPU to avoid a separate small CUDA launch.
Partition matrices always use the CPU today. S4 uses bounded CUDA similarity
when GPU mode is available; GPU mode is not evidence that every small operation
executes on the GPU.

Opportunities: balance triangular CPU pair work by pair count rather than equal
row counts; pipeline host tour construction with CUDA consumption using bounded
buffers; batch many small partition matrices into one CPU task/CUDA launch.
Benchmark the small-matrix CPU/GPU threshold. The global S4 matrix is modest
at 2,001 species (about 15.3 MiB after normalization), so optimizing component
objects and indexes is likely more useful there than reducing matrix precision.

Code: [SimilarityMatrixBuilder](../src/stelarx/completion/SimilarityMatrixBuilder.java),
[TripletTourBuilder](../src/stelarx/completion/TripletTourBuilder.java),
[SimilarityMatrix](../src/stelarx/completion/SimilarityMatrix.java),
[SortedRowsBuilder](../src/stelarx/completion/SortedRowsBuilder.java),
[CUDA similarity](../src/native/stelarx_similarity.cu).

### 1b-C/5. S4 scoped completion and candidate streaming

Completion mutates independent copied components in parallel **within** a batch.
Taxa are inserted in deterministic species-ID order, beside the best present
anchor from the precomputed row. This is the existing nearest-anchor procedure.
The normal inference path batches 64–256 components. It then serially hashes
completed nodes, deduplicates clades and local transitions into X/DP, and
retains a compact exemplar only if that tree contributed a new clade.

The exemplar has no node graph: it shares the ordering and position indexes
needed to recover candidate membership. After a batch, source references are
set to null and completed node graphs become collectible. UPGMA is emitted
after all DISCO batches. Completion rows are then dropped. Java reclamation
occurs through GC; nulling a reference does not guarantee an immediate RSS drop.

UPGMA's n−1 merge decisions are sequentially dependent. Within each merge,
the global clusterer parallelizes best-pair reduction, row updates and stale
row rescans. It consumes the matrix triangle instead of copying it when safe.

Opportunities: build per-worker emission buffers, followed by deterministic
deduplication, to overlap completion and extraction. Memory quotas must bound
buffers and simultaneously live batches. Compact or sparsify exemplar indexes;
nulling completed roots alone does not remove their retained O(n) position
maps. Exact duplicate components may be completed once if topology, labels,
scope and anchor ordering all agree; their multiplicities must still count
in similarity evidence. Deduplicating only by observed topology is insufficient.

Code: [ScopedTreeCompleter](../src/stelarx/pro/ScopedTreeCompleter.java),
[S2CandidateStreamer](../src/stelarx/pro/S2CandidateStreamer.java),
[UPGMAClusterer](../src/stelarx/completion/UPGMAClusterer.java).

### 1b-D. S6 backbones, edge placement, partition trees and NNI

The production four-round loop is currently sequential. At n≥100, each round
selects approximately `sqrt(n) log2(n) / 4` backbone species, preserving the
existing size rule and seed. It restricts original genes for weight evidence
and raw DISCO components for candidate generation. Completion intersects the
duplication scope with the selected species. Backbone completion is parallel
over components. A small local triplet matrix/UPGMA supplies candidate guides;
STELAR's triplet DP infers the backbone. Its temporary hash indexes are released
after cluster/partition/transition construction, and backbone scoring buffers
are local to that call.

Triplet scores then assign each remaining species to one edge of the fixed
backbone. These assignments are independent except for deterministic RNG
tie-breaking, but the current assignment loop is serial. The focused CUDA
query returns two m×m count slices for m backbone species. It scans indexed
memberships containing the inserted species, rather than all possible triplets.
CPU code evaluates edge scores from those counts.

For n≤256, immutable focus lists reside on the GPU. For larger n, they reside
in native host vectors; a CUDA query compacts/uploads only relevant partitions
and selected species. This deliberately trades some host work/transfers for
bounded VRAM. Per-query device scratch is freed after copying focused results.
There is no resident n³ tensor. A separate small guide-focus cache, when used,
has a 32 MiB admission cap.

After edge assignment, a single component traversal distributes observed
leaves to disjoint groups using small-to-large maps. No partition completion
is performed. Currently restricted trees for **all** groups are collected,
then each group's CPU similarity matrix is built serially; that group's source
list is nulled afterward. The returned matrices also coexist until their
UPGMA trees are constructed, when matrix references are nulled one by one.
`upgmaGroup` uses its own serial priority queue and a dense `(2m−1)²` double
scratch table; this is distinct from the parallel global `UPGMAClusterer`.

NNI uses cached local decisions and up to three borrowed CPU colour states.
Each native state holds three colour counts per speciation child and updates
only partitions touched by species whose colour changed. JNI does not create
an independent 28-thread pool for each query. Java workers evaluate bounded
windows and commit changes in a deterministic order. More workers need more
mutable state and can disrupt colour locality, so increasing them blindly can
increase memory and reduce speed.

Only completed full greedy guides survive Phase 1b. The original uncompleted
DISCO pool is released with `guideData`; the native CPU/GPU support is explicitly
closed before the final weight phase. The CUDA index destructor calls cudaFree;
the native CPU destructor deletes vectors and may call malloc_trim for large
indexes. Java arrays become collectible, with an explicit GC hint at the phase
boundary. Native allocated pages, Java live heap and OS RSS are distinct metrics.

Opportunities, in likely useful order:

1. Replace raw components' dense indexes as described above; reuse them across
   rounds without regenerating DISCO.
2. Process a bounded group window through restriction → matrix → UPGMA, returning
   only partition trees. This shortens both restricted-tree and matrix lifetimes.
   Preserve the current single distribution pass or use compact per-group tokens
   to avoid repeatedly scanning every component.
3. Batch fixed-backbone taxon assignments into CUDA tiles and reuse selected maps
   and device scratch. Precompute RNG draws/tie choices in input order so parallel
   scheduling does not change reproducibility. Bound memory by batch size × m².
4. For CPU mode, parallelize assignments with a small measured number of borrowed
   states. Avoid nested tasks on the same fixed thread pool.
5. Build independent group matrices/trees concurrently with a memory-based worker
   cap and a serial inner path. Current pair builders submit tasks to the shared
   executor, so simply submitting the outer groups there risks pool starvation.
6. Consider concurrent rounds only after profiling. It multiplies backbone trees,
   matrices and scorer states; bounded assignment/group parallelism is a safer
   first improvement.

The old direct triplet insertion/NNI path is no longer selected by the CLI for
100 or fewer species; those analyses follow S4 before constructing any S6 guide
data. The internal direct-guide routine remains available to callers.

Code: [S6S2BBGuideData](../src/stelarx/pro/S6S2BBGuideData.java),
[S6GreedySearch](../src/stelarx/pro/S6GreedySearch.java),
[S6DynamicTripletSupport](../src/stelarx/pro/S6DynamicTripletSupport.java),
[native colour scorer](../src/native/stelar_pro_s6_triplets.cpp),
[focused CUDA scorer](../src/native/stelar_pro_s6_triplets.cu).

### 2–5. Hashing, canonical clades, original partitions and DP transitions

These construction loops are mostly serial today. Per-tree occurrence prefix
arrays coexist with the duplicate-invariant subtree hashes. The latter merge
species sets small-to-large, retain hashes only for required speciation-rooted
bipartitions, and release donor bags. Candidate and gene partitions are
deduplicated by canonical hashes; repeated observed partitions retain frequency.
DP transitions are deduplicated before the weight phase. S4 uses the original
tree hashes for observations; S6 constructs separate gene and guide hashes.

After their consumers finish, `UniqueTaxonSubtreeHashes.release()` drops its
node lookup maps. Both prefix-array references are nulled before final weights,
and Main requests GC. Candidate exemplars and original membership indexes remain
needed by weights; DP and cluster tables remain needed by reconstruction.

Opportunities: parallel per-tree hashing with worker-owned occurrence scratch,
then stable table merges; primitive cluster/split IDs and CSR transitions instead
of many HashMap/HashSet/hash-array objects; fuse traversals where the same nodes
are scanned repeatedly. Test equal-score tie order as well as maximum score:
changing hash-table insertion order may change the selected topology even when
the candidate set and optimum score are unchanged.

Code: [PrefixHashArrays](../src/stelarx/hash/PrefixHashArrays.java),
[UniqueTaxonSubtreeHashes](../src/stelarx/pro/UniqueTaxonSubtreeHashes.java),
[ClusterTable](../src/stelarx/cluster/ClusterTable.java),
[PartitionTable](../src/stelarx/partition/PartitionTable.java),
[DPTable](../src/stelarx/dp/DPTable.java).

### 6. Final triplet weights: shared S4/S6 implementation

Reachability pruning selects unique splits whose parents can be reached from
the root. CPU mode scores independent splits on the fixed thread pool. CUDA's
active smaller-side kernel assigns **one thread per split**, and that thread
loops over every unique original rooted partition. Four child/cluster
intersections determine a binary partition's contribution, multiplied by its
frequency. It scans the smaller leaf range, suppresses repeated species copies,
and binary-searches sorted target position vectors. This is species-set
intersection, not copy-count intersection. Only original gene partitions supply
observations.

The GPU retains flattened orderings, taxon-position CSR, partitions and optional
range descriptors for one weight call. Split input/output buffers are batched;
static data is reused across batches and freed when JNI returns. Java receives
one score array, indexed by canonical split IDs. There is no full split ×
partition score matrix. The Java packing of the active smaller-side index is
currently serial. JNI may temporarily copy Java arrays, increasing peak RSS.

Let Q be reachable splits, P unique observed partitions, and I the average cost
of an intersection. Work is approximately O(Q P I); adding splits increases work
even when the final DP is tiny. In this kernel most parallelism is across Q;
the P loop inside each thread is serial. Therefore a small final Q can
underutilize a large GPU, while variable range sizes also produce uneven
thread work.

Opportunities:

1. Precompute each occurrence's previous-copy position. Testing `prev[pos] < lo`
   then identifies the first copy in a source range without another binary
   search. This adds one integer per occurrence but preserves exact semantics.
2. Use a sparse/bitset hybrid for species intersections. Bitsets work at higher
   taxon counts too: they need ceil(n/64) words, so the cost/memory advantage
   depends on n and range density. Retain multicopy distinct-species semantics
   and test polytomies/complements before enabling the dormant alternate path.
3. Tile the split × partition work and reduce exact integer partial scores.
   Warp/block cooperation can expose P parallelism for small Q and shorten long
   serial loops. Benchmark against extra reduction/traffic/register cost.
4. Cache reusable **cluster × child-set intersections in bounded tiles**, since
   many splits reuse a cluster. A full global intersection table is potentially
   enormous and should not be allocated.
5. Prefix-sum tree lengths, then pack tree/index segments in parallel; reuse
   native/device buffers between backbone calls where ownership is explicit.
6. Add immediate launch/copy error checks and optional batch-duration diagnostics
   around long native launches. The earlier R4 S2 stalls are not explained by
   this source audit; reduced batching alone was not a proven fix. Diagnostic
   coverage should precede throughput changes in that path.

A better GPU can help if this stage is compute or memory-throughput limited,
but launch/synchronization, host packing and data-dependent searches also matter.
Neither maximum Java threads nor more VRAM guarantees a proportional speedup.
Exact score parity is required for every proposed kernel replacement.

Code: [WeightTable](../src/stelarx/weight/WeightTable.java),
[CUDA smaller-side kernel and JNI](../src/native/stelarx_weight.cu).

### 7. DP and reconstruction

The inference DP is a serial memoized recursion over reachable clusters.
Scores and best splits are stored once per visited cluster; reconstruction uses
candidate exemplars. No CUDA DP is active in the default local modes.
Cross-tree candidate construction has a separate optional CPU/GPU path, which
does not run by default. Weight scores/DP tables live until reconstruction ends;
the JVM releases them after the analysis ends.

Opportunities: if profiling makes this phase significant, use dense cluster IDs,
size-ordered dependency levels and parallel per-level evaluation. Preserve the
current tie rule. On R4 this phase took milliseconds to 0.3 seconds, so it is a
low-priority target compared with S4 weights or S6 guide construction.

Code: [Inference](../src/stelarx/dp/Inference.java),
[Threading](../src/stelarx/util/Threading.java),
[PhaseLogger](../src/stelarx/PhaseLogger.java).

## Suggested next experiments

For memory, first replace dense indexes on uncompleted DISCO components and
shorten S6 group lifetimes. For S4 speed, first compare previous-copy indexing
and exact sparse/bitset intersections, then cooperative partition tiling.
For S6 speed, first batch fixed-backbone placements and profile its separate
restriction, backbone-weight, group-matrix and NNI work. Keep input, seed,
candidate hashes, optimum scores and topology in parity checks; measure RSS
and process VRAM separately, running one inference at a time.

## C++ update, 2026-12-01

Reviewed against `cpp/src/{core,indexed,s4,s6,main}.cpp` and
`cpp/cuda/backend.cu`. The Java audit above remains a record of the Java
implementation; the changes below are native C++ only. All production and current temporary modes accept I1/I2,
defaulting to I2. All eight standard temporary CPU/CUDA executable paths were
rebuilt and passed 80 selector/score/topology/cross-tree checks.

### What the runtime measurements show

The following November measurements predate the December optimization work.
They must not be used as controlled before/after timings for the new build.

Java already performs expensive weight calculation in native CUDA. Removing
JNI eliminates that boundary and Java object/GC overhead, while the native
implementation still performs indexed membership searches and the same
candidate-by-observation work. I1's faster
intersection algorithm also contributes to its native speed; that improvement
cannot be attributed to C++ alone. Java's CPU hot loops are JIT compiled.

On 200-taxon estimated replicates, native s3 I2's mean **all-call** weight time
is 0.51 s out of 11.02 s wall. On 2,000-taxon R1, native s3 I2 reports 134.52 s
candidate preparation (including 20.34 s of backbone weights), 5.00 s final
weights, and 229.23 s whole-command wall. Existing timers do not isolate all
restriction, hashing, placement, NNI and preprocessing costs. Finer phase
timers/profile data should precede claims about the largest CPU cost.

### Implemented in this update

The proposal numbers here follow the eight-item list discussed with the user.

| Proposal | Implementation |
|---|---|
| 1: Reuse original observations | Main constructs one immutable original-gene observation table, shared by S3 placements/NNI and final DP. Backbone restrictions still have their own subset-specific observations. |
| 2: Batch placements and index relevant partitions | Fixed-backbone queries run in batches of at most eight with a 16 MiB output target. CUDA reuses selected-species uploads and lazily caches species-to-partition posting rows under a host-memory quota. Queries only score their relevant partitions. CPU mode evaluates independent queries on bounded workers. Edge choices and RNG draws remain in original species order. |
| 3: Parallel restriction/hash preparation | Independent families prepare restriction results and I1/I2 hashes/indexes on bounded workers. Stable input-order merges preserve canonical IDs, partition multiplicity and tie order. |
| 4: Stream backbone component proposals | After observed similarity is complete, 64–256 restricted DISCO component trees are completed, their candidates extracted, and their graphs released. It is these component trees, not the four final backbones, that required bounded lifetimes. |
| 7: Early cleanup | Original gene graphs are released after their last restriction/diagnostic consumer. Observation/candidate construction-only interning tables are frozen and freed before weights; membership indexes and reconstruction dependencies remain. |
| Independent partition UPGMA | The existing one-pass direct group-matrix accumulation is retained. Independent UPGMAs build private trees concurrently; each matrix is freed on completion. Trees attach in stable edge/node order. Worker count uses a conservative 256 MiB aggregate scratch estimate, with one oversized group allowed to run alone. |

S3 backbone candidate extraction now also admits the nodes inserted during
completion, using S2's `original=false` proposal semantics. This corrects the
earlier event-tag filter: synthetic joins are proposals, not original biological
observations. Original tagged genes remain the only scoring evidence. This
candidate correction can change the inferred topology; optimization parity is
therefore checked against a frozen build with only that correction, rather
than requiring equality with the unchanged Java S6 filter.

All group numerator matrices still coexist for the one-pass accumulation.
They are released individually during UPGMA; this update does not claim fully
streamed group-matrix construction or concurrent S3 rounds.

The fresh, sequential S3 I2 check reduced mean wall time on the ten 200-taxon
replicates from 7.03 to 6.43 seconds and mean peak RSS from 183.2 to 174.4 MiB.
On 2000-taxon R1, wall time changed from 156.05 to 142.14 seconds and peak RSS
from 1212.9 to 1114.1 MiB. All eleven runs match the completion-corrected
reference in rooted topology, exact score and every scored-split count.
These are observed single-run comparisons, not guaranteed speedups.
[Full validation and limits](../cpp/VALIDATION.md#s3-candidate-correction-and-efficiency-2026-12-01),
[per-run measurements](../cpp/validation/s3-optimizations-20261201/benchmark/SUMMARY.md).

### Remaining priorities

| Priority | Opportunity | Effect and implementation constraint |
|---|---|---|
| 1 | Reduce I2 GPU membership/search work | Reuse sparse row searches for sibling ranges, specialize scalar/single-copy cases, and cache repeated cluster-child intersections in bounded tiles. Focused-query buffers are reused now; overlap with pinned double buffers/streams remains unimplemented. Preserve indexed tuples and distinct-species semantics. |
| 2 | Reduce temporary allocation and worker-pool resizing | `children()` still creates vectors; small-to-large merging also allocates transient bags. Reusable worker scratch/arenas and a fixed maximum-size worker pool need separate profiling and parity checks. |
| 3 | Further shorten group-matrix lifetimes | All numerator matrices are needed by the preserved direct accumulation pass. Compact per-group tokens or a bounded matrix window need a separate design; simply rebuilding each group's restrictions would lose the existing single-pass advantage. |
| 4 | Optional CPU LTO/PGO/native-target builds | Current flags already use `-O3`. Measure representative profiles and portability tradeoffs; avoid fast-math because matrix ordering/ties must remain deterministic. |

GPU intersection/search work is more important to s2's final weight phase.
Faster CUDA kernels alone cannot
remove the CPU preparation, placements and NNI in s3. Most scheduling/reuse
ideas are possible in either language; explicit arenas, layout control, templates
and unified native CUDA ownership are especially convenient in C++.

### Remaining memory work

- Reuse inactive UPGMA rows instead of maintaining scratch for all `2m-1` nodes.
  Further bound simultaneous group numerator matrices as described above.
- Use 16-bit completion-anchor IDs up to 65,536 species. The current table is
  32-bit; at 2,001 species this saves about 7.6 MiB, so it is secondary here.
- Compact retained source indexes only when a few referenced ranges keep a
  much larger forest alive. Measure occupancy before adding compaction cost.
- Complete exact duplicate components once only if labels, topology, scope and
  anchor rules match; retain their full multiplicity in matrix evidence. Its
  benefit is unknown until duplicate rates are measured.

### Already implemented; remove from the future-work list

Compact raw DISCO components without global per-component position maps;
bounded parallel family decomposition/completion; immediate disposal of native
s2 completed graphs; direct group matrices without restricted group forests;
in-memory backbone restrictions; previous-copy occurrence indexes on CPU/CUDA;
cooperative CUDA observation reduction within each split; canonical IDs and CSR
transitions; I2 GPU cross-tree construction; and bounded RAII-owned GPU storage.

Source anchors:
[s3 preparation](../cpp/src/s6.cpp),
[shared final observations and cleanup](../cpp/src/main.cpp),
[worker pool](../cpp/src/core.cpp:538),
[indexed hashing](../cpp/src/indexed.cpp:426),
[CUDA indexed membership](../cpp/cuda/backend.cu:484),
[staged focused queries](../cpp/cuda/backend.cu),
[completion rows](../cpp/src/s4.cpp:295).
