# Temporary C++ s2: guide-bounded and corrected top-down scopes

These two executables are isolated overlays of native s2 (Java S4). Compile
with make cpu gpu. Current production core/main/backend objects are shared;
the temporary-only `s4_bridge.cpp` includes the current S2 source-backed
algorithms without changing production source or linking a duplicate s4.o.

~~~
bin/stelar-pro-cpp-s2-guide-bounded --search-space s2 -i genes.trees -o tree.tre
bin/stelar-pro-cpp-s2-top-down --search-space s2 -i genes.trees -o tree.tre
~~~

CPU-only executable names end in -cpu. The unchanged CLI flags remain
available. No S1 candidates and no cross-tree transitions are added by default.
Both variants accept `--intersection I1|I2`, defaulting to **I2**. This selects
the shared candidate/observation representation, weights and optional CUDA
cross-tree constructor. The standard CPU/CUDA executables were rebuilt and
validated on 2026-11-30; historical binaries were preserved separately.
--cross-tree-splits independently changes transition construction after these
candidate trees are emitted. --exhaustive explicitly selects the shared
production exhaustive construction: S1 candidates plus global DISCO completion.

## Exact scope rules

The reference is the archived Java S4 overlay at
data/sim200_500/stelar-s4-scope-extended-first250-20261128/temporary-source.
For a component detached at duplication vertex v, B_v is the original distinct
species union below v, before any DISCO cuts. E_v is the union of ORIGINAL
off-path speciation siblings above v, before cuts can remove those species.
Observed B_v always wins over exclusions; exclusions filter inferred additions.

The guide-bounded version maps original leaves to the global triplet-UPGMA
guide and merges guide LCAs once per original internal node, bottom-up.
Writing H_v for the species below that mapped guide LCA, its target is
B_v union ((H_v minus B_v) minus E_v).

The corrected top-down version starts with B_v. It additionally inherits only
species INSERTED into its completed parent whose original completion anchor
falls in this cut's surviving residual arm, excluding E_v. Insertions are
simulated in ascending species-ID order with the same nearest-anchor rows as
completion. An inserted anchor carries its original leaf's identity, so chains
of newly inserted anchors preserve their original attachment lineage. This
simulation needs no completed parent graph. Components filtered below four
observed leaves remain in the dependency graph for routing.

In BOTH variants the residual top component targets ALL registered species,
as in the archived Java variants. This differs from production strict s2's
observed-family top scope and can itself increase candidate counts.

Both use the unchanged observed-component triplet similarity, nearest-anchor
completion, global UPGMA candidate, unique candidate/transition interning, and
original tagged multicopy-gene triplet observations for final weights.

## Memory and parallelism

As of 2026-12-30, raw components use production's compact leaf/shape streams,
not retained node graphs. The scope pass stores only packed missing masks for
those components. At most min(32, threads) family plans coexist.
Full and residual masks are consumed on the live postorder frontier; retained
per-cut masks are trimmed packed 64-bit words. A shared O(n log n) guide index
uses leaf intervals, not one species bitset per guide node. Top-down workers
reuse one O(n) original-anchor array. All planning is iterative.

As in production s2, the triplet similarity is one packed half matrix (CUDA
row tiles when allowed) and the completion anchors come from the 64 nearest
species of every species plus a search over a component's species, never an
n x n rank table. Top-down routing reads the same lists and matrix, also for
filtered components, before UPGMA consumes the matrix. Guide-bounded scopes
need the UPGMA guide before completion, so UPGMA runs on a copy of the matrix
(at most the memory of the former matrix plus rank table). test_scopes checks
both kinds against the rank-table stages: masks, completions, guide and
candidate counts, including list widths that force the search.

Scope assignment and ordinary completion run across independent family/component
slots. Candidate fingerprints and exact pool lookups now use production's
parallel batch `add_trees`; stable interning preserves input/component order.
Only a bounded batch is expanded into trees, then destroyed immediately.
The owning CLI releases original gene graphs after scope planning; final
observations already own the indexes they need. Scoring kernels, adaptive
available-memory/VRAM budgets, parsing and preprocessing are the current shared
native implementation. Scope planning is logged separately from decomposition,
similarity, anchors, UPGMA, completion and candidate insertion.

The transfer preserves the scope algorithms and their original speciation
exclusions. It applies to both top-down and guide-bounded because they share
the construction path. The December 30 replay and tests are recorded under
`cpp/validation/temporary-optimization-5000-20261230`.

## Tests

make test checks observed B_v precedence, ancestral speciation exclusions,
nested guide resets, globally missing top-down species, insertion-anchor chains,
filtered intermediary routing, input immutability, and 64-bit mask boundaries.

python3 test_parity.py compares complete ordered missing masks and completed
tree strings with the archived Java S4 algorithms, including 266 families over
the archived scope fixture and deterministic random 12-/70-species families.
C++ threads 1 and 4 produce exactly the same records. Evidence is retained in
validation/scope-parity.json; generated builds, binaries and validation files
are ignored.
