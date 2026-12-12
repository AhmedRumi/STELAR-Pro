# C++ S2/S3 compact-I2 CUDA check (2026-12-11)

The compact-I2 change is implemented once in `cpp/cuda/backend.cu`. Native S2
(`--search-space s2`, corresponding to Java S4) and native S3 (`--search-space
s3`, corresponding to Java S6) both call `infer`/`cuda_weights`. S3 uses that
same function for four subset-backbone DPs and its final DP. All 50 new
multicopy weight calls logged the compact path; no separate S2/S3 kernel was
needed. The new inverse row stores a singleton position inline and uses a
sorted occurrence list plus binary search only for duplicated species.

## sim500_dup0_ILS25, replicate 01

All methods started from the unprepared 1,000 estimated gene trees and ran on
the same RTX 4060 Laptop GPU, one at a time. Wall time includes input
normalization, rooting/tagging where required, and inference. X's input parser
required binary-root normalization; it does not use duplication tags. The X
and S1 rows are from the matched raw-input comparison earlier the same day.
S2/S3 show medians of three separate old/new runs to reduce wall-time noise.
RF is normalized unrooted RF against `01/s_trees.tree` (501 taxa).

| Method | Wall time (s) | CUDA weight time (s) | Peak host RAM (MiB) | RF rate |
| --- | ---: | ---: | ---: | ---: |
| STELAR-X, first | 18.20 | 8.95 | 1,827 | 12.85% |
| STELAR-X, repeat | 18.35 | 8.98 | 1,789 | 12.85% |
| STELAR-Pro S1 | 14.05 | 7.51 | 172 | 12.85% |
| STELAR-Pro S2, pre-change | 14.60 | 10.90 | 415 | 12.25% |
| STELAR-Pro S2, compact inverse | 9.35 | 7.37 | 415 | 12.25% |
| STELAR-Pro S3, pre-change | 6.20 | 0.65 total across five DP calls | 247 | 12.25% |
| STELAR-Pro S3, compact inverse | 6.00 | 0.46 total across five DP calls | 247 | 12.25% |

S2 scored 111,710 final-DP splits. S3 scored 39,154 splits across four
backbone DPs and 506 in the final DP. S3's search-space construction is the
main cost, not triplet-weight calculation. The first new S3 external wall
reading was 7.75 s despite a 5.75 s internal timer; its next two wall readings
were 6.00 and 5.98 s, so the table uses the three-run median.

## sim200_dup1_loss1, replicates 01–10

Both binaries ran serially with 28 CPU workers and `--gpu-strict --intersection
I2` on the same existing species-mapped estimated inputs. Each timed run
includes its own rooting/tagging and inference; input species-label assembly
and compilation are excluded. The pre-change executable is
`/tmp/stelar-pro-cpp-pre-singlecopy-20261211`; the updated executable is
`cpp/bin/stelar-pro-cpp`. Wall time and RAM are GNU `/usr/bin/time` values.
Weight time is the sum of logged CUDA weight calls. RF is normalized unrooted
RF against each replicate's true species tree (201 taxa).

| Method | Mean wall (s) | Mean CUDA weight (s) | Mean peak host RAM (MiB) | Mean RF rate | Mean scored splits (all DPs) |
| --- | ---: | ---: | ---: | ---: | ---: |
| S2, pre-change | 4.70 | 3.51 | 231.1 | 7.12% | 51,477 |
| S2, compact inverse | 3.84 | 2.88 | 231.7 | 7.12% | 51,477 |
| S3, pre-change | 2.84 | 0.38 | 195.1 | 7.12% | 31,095 |
| S3, compact inverse | 2.80 | 0.33 | 195.3 | 7.12% | 31,095 |

| Replicate | S2 old/new wall (s) | S3 old/new wall (s) | S2 RF | S3 RF |
| --- | ---: | ---: | ---: | ---: |
| 01 | 6.43 / 4.00 | 2.70 / 2.75 | 10.10% | 12.12% |
| 02 | 5.05 / 4.26 | 3.10 / 3.09 | 12.12% | 9.60% |
| 03 | 4.58 / 4.12 | 3.18 / 3.08 | 8.08% | 7.58% |
| 04 | 4.55 / 3.81 | 2.25 / 2.20 | 3.03% | 3.03% |
| 05 | 3.75 / 3.25 | 2.84 / 2.77 | 5.56% | 6.06% |
| 06 | 4.24 / 3.45 | 2.63 / 2.55 | 6.06% | 6.06% |
| 07 | 4.20 / 3.64 | 3.04 / 2.93 | 6.57% | 5.05% |
| 08 | 4.85 / 4.09 | 3.03 / 3.02 | 2.53% | 2.53% |
| 09 | 4.68 / 3.83 | 3.20 / 3.14 | 14.65% | 16.16% |
| 10 | 4.70 / 3.99 | 2.45 / 2.43 | 2.53% | 3.03% |

Every old/new pair produced a byte-identical species tree, the same final
triplet score, and the same number of scored splits. An additional R01 run
with `--verify-weights` produced byte-identical per-candidate weight files for
S2 and S3. The CUDA indexed parity suite also passed. S2 benefits more because
its single large weight calculation dominates total runtime. S3's five weight
calls total only about 0.3–0.4 seconds; its remaining time is mostly candidate
construction and preprocessing.

Raw tree, log, and GNU-time artifacts are under
`/tmp/stelar-s2s3-i2-20261211/` (temporary; not a durable archive).
