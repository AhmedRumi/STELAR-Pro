# Partition-DP validation

## 2026-12-30 optimization port

The current CPU and strict-CUDA suites pass for I1 and I2, each with cross-tree
splits off/on. They compare one-pass compact group inputs to independent
`restrict_tree` results, including duplicate leaf occurrences, original event
tags, component order and exact missing masks. Distributed group DPs match the
previous subset-DP helper in topology, exact score and scored-split count.
Tests include imbalanced trees, nonbinary fallback detection, 64/65-species
groups (the CUDA-similarity boundary), input immutability, released compact
inputs, independent production backbone/placement preparation, CPU/CUDA parity
and one/four-worker determinism. A CPU AddressSanitizer/UBSan run of the new
distribution/preparation helpers also passes.

Evidence: `cpp/validation/temporary-optimization-5000-20261230/tests/`.
The same folder's parent contains the fresh seven-configuration 5000-taxon R1
replay, archived executable hashes, phase metrics and exact old/new checks.

## Original validation record

Executed locally on 2026-11-30. Both isolated executables were built with C++17
and the unchanged production core/CUDA objects. No production source or binary
was rewritten.

| Check | CPU | CUDA |
|---|---|---|
| Group DP versus separately assembled restriction/completion/UPGMA/DP oracle | Pass | Pass |
| Exact inferred local score versus whole-tree rescoring from original genes | Pass | Pass |
| Singleton, pair and three-species groups | Pass | Pass |
| Empty original genes and components: binary scaffold, exactly zero evidence | Pass | Pass |
| Completion joins retain the production backbone event filter | Pass | Pass |
| Original genes and raw components remain immutable | Pass | Pass |
| Backbone topology and species-to-edge assignments match independently compiled production preparation | Pass | Pass |
| Full 129-species fixture, two rounds, one/four workers: identical rooted topology and exact score | Pass | Pass |
| Cross-tree candidates enabled/disabled in local inference | Pass | Pass |
| CPU versus strict CUDA full guide topology and exact score | — | Pass |

Commands executed successfully:

```sh
make -j4 cpu gpu build/test build/test-gpu
build/test
build/test-gpu --gpu
```

`baseline_probe.cpp` includes the unmodified production translation unit in a
separate object. It runs the original backbone/placement recipe and stops before
partition trees. This checks that changes measured by the experiment begin at
the partition-tree stage. The independent subset oracle in `test.cpp` constructs
local maps, restrictions, scope intersections, observed-only matrix, completion,
candidate filtering, UPGMA and scoring through the public primitives.

These fixtures test algorithmic invariants, not a runtime claim. Dataset timing,
RF and process/GPU memory are collected separately by the parent benchmark.
