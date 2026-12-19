# Rows 64 through 67: one old carry response is missing

The [64-row carry](p05_full32_metric_d9_materialized_64_carry-20261203.md) remains certified with unit **55197 modulo 65521**. The next panel stopped before its corrected target was available. This is a cost blocker, not a membership obstruction.

Of the 22 carried kernel columns, 21 have all four literal reads committed on natural rows (64,65,66,67). The missing four-entry coefficient is the symmetric-traceless **31110 (q_0h), left copy 1, raw right copy 0**, with current witness weight **57639** modulo 65521. Its raw right norm is 40360. The already committed left-copy-0 read with the same raw right vector is ((0,24611,0,54726)).

The shared right action consumed 2,364,182 moves and the first exterior read 6,310,885. The second exterior read crossed the remaining 6,324,933-move allowance at 6,324,934. No value from that incomplete response was used. The 21 completed kernel terms give the partial witness contribution ((22700,14334,3479,63163)); this is **not** the residual. The grouped 42-top-column contribution and all new candidate screens are still pending.

The cheapest next exact read to try is a single-right-copy dual restricted to the four wanted rows, contracted against left copy 1 alone. Normalize the right response once with the known raw norm, fold each literal row before exterior transpose, and cache that right response across the four covectors. Keep left copy 0 from the ledger rather than charging another left descent for it. If the combined four-row dual is too large, use two disjoint row-pair checkpoints under the same cap. This route was not launched.

The blocked panel wrote 84 literal cells and counted 102,490,920 completed moves across its bounded blocks, in 125.96 s and at most 891,437,056 bytes RSS. The independent materialization of the two previous folded pivots completed first, using four disjoint reads and no repeat of committed cells. No candidate value or rank bound is claimed on rows 64 through 67. No source, atlas or top read was replayed.

[Panel checkpoint audit](p05_full32_metric_d9_genuine_panel64_carry_blocker-20261203.json) · [Literal ledger](p05_full32_metric_d9_genuine_panel64_carry_blocker-20261203-ledger.json) · [Run logs](p05_full32_metric_d9_genuine_panel64_carry_blocker-20261203-input.tgz).
