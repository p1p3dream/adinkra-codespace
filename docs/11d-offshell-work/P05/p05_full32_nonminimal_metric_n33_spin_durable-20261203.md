# N[3,3]: Durable signed continuation and coefficient

Only the two authorized uncommitted failed-transaction spills, `run-4679.bin` and `run-4680.bin`, were unlinked. Their hashes and single-link identities were sealed before unlink. Open-file and process checks were clear, four direct-stage manifests were unchanged, and all 28 committed A1 runs were hash-verified before and after. This reclaimed 2,062,281,084 bytes and left 2,079,057,146 bytes below the aggregate 6 GiB disk cap before the new continuation. See the [cleanup receipt](p05_full32_nonminimal_metric_n33_orphan_cleanup-20261203.json).

The single continuation started from the existing [signed B checkpoint](p05_full32_nonminimal_metric_n33_spin_fold-20261203.json). Regenerating the unsaved reduced A1 reproduced all six previously measured counts, including its 440,731,890-word A2 forecast. The three power files and the final weighted angular polynomial were saved atomically. The direct A1 and B fold were not rerun.

| Power | Pair words | Nonzero output keys |
|---|---:|---:|
| A1 | 276,232,293 | 2,170,568 |
| A2 | 440,731,890 | 817,328 |
| A3 | 26,441,325 | 41,941 |

The weighted angular polynomial has 41,942 keys. The grouped ordinary terminal read produced 567,359 distinct requests from 30,711 complete groups. The 12 literal cofactor controls passed. Six hash-bound cofactor ranges cover `[0,567359)` exactly. The read-only verifier checks all checkpoint hashes, range endpoints, strictly increasing request keys and modular sums. There was no contraction replay.

Modulo 65521, the raw numerator is **41330**. Finite-comparison normalization gives **5409** for independent N[3,3]; the orthogonal result is **59714**, obtained by applying `26824*(5409-2715)` modulo 65521 before any further prefactor.

The continuation took 165.90 seconds and had maximum resident set size 254,115,840 bytes. The work, disk, angular-memory and live-request guards were unchanged. No switch accumulator or projected scalar is reported here.

[Run receipt](p05_full32_nonminimal_metric_n33_spin_durable-20261203.json), [read-only verification](p05_full32_nonminimal_metric_n33_spin_durable-20261203.verify.json).
