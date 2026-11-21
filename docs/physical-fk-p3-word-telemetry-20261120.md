# What takes time in the exact cubic worker

20 November 2026. A native-atomic shadow resumed the authenticated group-27 checkpoint at word 134 and stopped after word 136. Across all 68 batches and 26,590,446 raw source terms, it reproduced all nine cubic artifacts, 228,096 embedded quadratic Gaussian coefficients, source hash continuations, and durable batch cursors. The live group-27 and group-28 workers continued on the same RTX 4090. This is a profile on a shared device, not a throughput comparison.

| Exclusive coordinator activity across two words | Wall time |
|---|---:|
| Cubic consumer | 17.089 s |
| Quadratic consumer and dispatch, all three primes | 9.079 s |
| Waiting for the source lanes | 3.233 s |
| Raw source accounting | 1.270 s |
| Exact host lane reduction | 0.113 s |
| Canonical host union construction | 0.352 s |
| Checkpoint, including device readback | 0.244 s |
| Other measured word computation | 0.001 s |
| **Word computation plus checkpoint** | **31.380 s** |

Inside the cubic consumer, CUDA events account for 16.607 s. Inside the quadratic consumer, they account for 8.807 s, including 8.253 s in contraction, 0.531 s in upload and 0.023 s in download. These two device totals are 81% of the measured word interval. Host accounting, reduction and union construction are 5.5%. The 3.233 s spent waiting for the source is not CPU time: the lanes run concurrently and their lowering pipeline includes GPU work and transfers. The full instrumented worker took 57.081 s including setup, compared with 49.313 s in the earlier native shadow on the same checkpoint under different contention. The comparison establishes exact parity, not the cost of the timers.

## Implication for optimization

Moving the measured host accounting, reduction and union to the GPU cannot remove more than their 5.5% share of this interval unless it also changes source waiting or another stage. The quadratic consumer alone accounts for 29%. Merely deferring its output readback will not address most of that: the measured device transfer is 0.023 s. The stronger next test is to replace the three per-prime quadratic contractions with one shared traversal.

The separate [primal Weyl stream](physical-fk-cubic-weyl-hook-20261119.md#shared-leading-and-cubic-stream) already has a common-integer leading plan and three-prime GPU accumulation. It reproduced the authenticated group-zero leading rows. Before replacing any canonical code path, replay it on the actual three-column checkpoint slice and verify the complete leading row layout, per-prime counts, reduction rules, restore semantics, and byte equality through a checkpoint. A canonical replacement would need that same result in a second production-sized group and an end-to-end timing comparison. The existing shadow does not claim those tests.

The [compact shared-row continuation](physical-fk-p2-compact-shared-20261120.md) now reproduces the complete quadratic coefficient delta on precisely this real group-27 interval. It supplies independent parity for the new contraction, not a canonical worker switch.

[Exact timing and parity receipt](../results/fk_eq40_20261031/physical-p3-word-telemetry-20261120/verified-profile.json), [independent timing verifier](../scripts/fk/verify_p3_word_stage_timings.py), and [isolated replay runner](../scripts/fk/run_p3_word_telemetry_shadow.sh). The stage timing stays out of source identities and checkpoint serialization. Neither live worker was restarted.
