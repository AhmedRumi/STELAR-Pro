# Native scope and partition-DP experiment harness

This harness compares the three isolated experiments with existing native s2/s3
controls on estimated `sim200_dup1_loss1` replicates 01–10. Each input contains
1,000 gene families and 201 species labels including the simulator outgroup.
It does not rerun the production controls or the full Java analyses.

From the repository root:

```sh
python3 cpp/temporary-builds/scope-partition-benchmark-20261130/check_java_s4.py
python3 cpp/temporary-builds/scope-partition-benchmark-20261130/test_cli_flags.py
python3 cpp/temporary-builds/scope-partition-benchmark-20261130/run.py --check-controls
python3 cpp/temporary-builds/scope-partition-benchmark-20261130/run.py
```

The first command compares both experimental native s2 executables against the
corrected archived Java S4 overlay on the first 20 matched-input families. Each
variant runs with CPU one/four workers and strict CUDA four workers. All six
cases match the exact rooted topology, candidate clade set and final score.
Generated evidence is in `validation/java-s4/parity.json`.

The tagged-fixture CLI test passes 26 checks of independent cross/exhaustive
switches, CPU/CUDA parity, the exhaustive override and s3's small-taxon fallback.
As in production, s3 rejects the s2-only `--exhaustive` option before fallback.
These checks run separately from the timed dataset experiment.

The benchmark verifies all 20 saved controls against input/truth/executable
checksums, commands, exact final score and an independently recomputed RF. The
three new methods then run sequentially with 28 workers and strict CUDA. A
run is resumed only when its command/input/binary signature matches. Compilation,
Java parity validation, input preparation and RF evaluation are outside timing.
GNU time measures the whole inference subprocess, including preprocessing and
rooting/tagging. Descendant-process GPU RAM is sampled and is a lower bound on
the peak, not a device-wide memory measurement. Controls and new timings were
measured on different dates; they are not a simultaneous paired speed trial.

Reports and all per-run evidence are saved alongside the data:
`data/sim200_500/sim200_dup1_loss1/stelar-cpp-scope-partition-20261130/`.
This contains `SUMMARY.md`, `results.csv`, `results.json`, `means.json`, commands,
trees, logs, GNU-time reports, GPU samples, executable/input provenance and
production source/binary hashes before/after. The final-split count excludes
earlier local calls; all-call counts sum splits across calls and are not globally
deduplicated. RF is normalized unrooted RF, retaining the outgroup (raw RF / 396).

Implementation and detailed algorithm tests:

- [Guide-bounded and top-down s2](../s2-guide-topdown/README.md)
- [Partition-DP s3](../s3-partition-dp/README.md)
- [Partition-DP validation](../s3-partition-dp/VALIDATION.md)

No production source or executable is modified by these experiments.
