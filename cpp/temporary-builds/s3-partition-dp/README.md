# Temporary C++ s3 with triplet-DP partition trees

Created and tested on 2026-11-30; updated on 2026-12-01 to inherit the corrected
production backbone recipe and its bounded candidate streaming. This isolated
experiment changes the partition trees inside native s3 (Java S6). Run this
executable with `--search-space s3`.

The 2026-12-08 rebuild also inherits production's aggregate triplet placement:
incremental CPU colour counts or bounded CUDA child-group reductions, with
O(backbone size) returned scores per query. Placements preserve the previous
triplet objective and tie RNG. Production still builds its partition trees
with UPGMA; this existing experimental executable retains its defining local
partition-DP recipe.

The 2026-12-09 source also inherits sparse virtual-tree placement plans, exact
CPU/CUDA accumulation and bounded fallbacks from production. CUDA keeps its
existing aggregate path below 64 backbone species to avoid sparse setup cost.
The usual `--cpu`/`--gpu` selection applies; no placement-specific flag exists.

The same update also inherits bounded parallel C++ preprocessing, now with up
to 32 workers, the shared 256 MiB estimated work budget and a maximum
of 32 buffered families. The accepted rooted-NNI-move limit per full guide
is now `20+floor(sqrt(n)*log2(n))`,
with up to 16 CPU NNI workers. GPU placement has no fixed 512 MiB cap by
default; its budget is free VRAM less a 2% safety margin. These changes
are shared production code, not alternative-only changes. Preprocessing retains
the original resolver/rooting/tagging outputs and ordered random tie sequence.
See the production README for the fixed family-work memory budget and fallback
behavior for custom external root/tag backends.

`--intersection I1|I2` is available; **I2 is the default**. The selection is
forwarded to backbone DPs, every partition DP, final DP, focused placements and
optional CUDA cross-tree construction. Both standard CPU/CUDA executable paths
were rebuilt and validated on 2026-11-30. Earlier binaries are preserved under
`cpp/validation/temporary-intersections-rollout-20261130/previous-bin/`.

For each nonempty taxon group assigned to a fixed backbone edge:

- One/two species have their unique rooted binary tree constructed directly.
- For at least three species, restrict the original event-tagged multicopy
  genes to that group and extract exact scoring observations from those genes.
- Separately restrict the original observed DISCO components, intersect their
  saved duplication scopes with the group and calculate local triplet
  similarity before completion.
- Complete toward the intersected scopes, add local UPGMA as a scaffold and
  infer the partition with the same candidate admission and triplet DP used
  for a backbone. Every completed proposal node, including an untagged synthetic
  join, supplies its candidate transition as in native s2. Completion never
  supplies new scoring observations.
- Attach the inferred local tree to the already selected backbone edge, then
  run the existing whole-tree triplet NNI and final DP unchanged.

The experiment does not run DISCO anew on restricted genes. Matrix evidence is
the observed restricted components; score evidence is the original restricted
genes. An empty observed component pool produces zero similarities and a
deterministic UPGMA scaffold; it does not create artificial triplet evidence.

The same helper is used for both backbone and partition DP. Backbone species
selection, placements and RNG consumption are unchanged. The configured
cross-tree option applies inside each local DP and in the final inference.
All CLI options come from the unchanged main object, including the at-most-100
species s3-to-s2 fallback. Flags which production s3 does not apply to its
backbone candidate recipe are likewise not applied to the new partition recipe.

## Memory and parallelism

The compact raw DISCO pool is reused across groups/rounds. Groups are processed
in backbone-edge order with only one restricted forest/DP workspace alive at a
time. Restricted scoring trees are released after observation extraction;
completed proposal trees are extracted in bounded batches and released before
weights. Original full-gene observations are shared across placements/NNI and
final DP. Global group matrices are no longer allocated. The final inferred
local node arrays are appended into the compact greedy tree and their temporary
representation is released after attachment.

Local restriction, observation preparation and completion use bounded workers;
similarity/weights and batched placements use the existing CPU/CUDA
backends. Serial outer groups avoid nested executor contention, simultaneous
local GPU allocations and nondeterministic candidate/attachment order.

## Build and validation

The Makefile shares core/main/backend objects and now tracks their actual source
dependencies through `../shared-objects.mk`. Stale objects are rebuilt before
linking the local overlay. From this folder:

```sh
make -j4 cpu gpu
make test
make test-gpu
bin/stelar-pro-cpp-s3-partition-dp --search-space s3 -i INPUT -o OUTPUT --gpu --gpu-strict
```

`generate_overlay.py` reads the production s6 source and performs individually
guarded replacements; it aborts if an anchor changes unexpectedly. The generated
file records the production source SHA256. `partition_dp.inc` contains the only
new algorithm helper. The original UPGMA helpers remain in the generated source
but are unused and optimized out; their compiler warnings are expected.

[Validation results](VALIDATION.md) describe the executed CPU/CUDA oracles.
