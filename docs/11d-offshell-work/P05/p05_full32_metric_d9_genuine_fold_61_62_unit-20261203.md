# Rows 61 and 62: all first 64 coordinates lift together

Retain the [62-row noncontiguous carry](p05_full32_metric_d9_genuine_second_disjoint_panel-20261203.md), including row 63. Two new genuine columns have a quotient determinant of **41334 modulo 65521** on rows 61 and 62. The combined unit is **55197**, so there is one characteristic-zero lift on natural rows **0 through 63**. No row beyond 63 was evaluated.

## The two folded responses

Modulo the good prime, the two most recent columns of the 62-row carry vanish on rows 61 and 62 after subtraction against the original 60 pivots. Thus both row functionals from that earlier subtraction remain valid. Each new read uses their literal packet combinations before exterior descent, and retains both values rather than only the transverse discriminator. The 51 cached completed candidates reproduce their prior two reads. For the direct probes, the actual archived top interpolation is applied to the folded reads of the old pivots.

| New genuine (q_0h) gauge | Divided right norm | Quotient ((61,62)) | (q_{62}-21052q_{61}) |
|:--|--:|:--|--:|
| Symmetric-traceless 31100, left 0, raw right 3 | 54265 | ((0,40607)) | 40607 |
| Symmetric-traceless 31110, left 1, raw right 0 | 40360 | ((14850,54988)) | 33479 |

The first response uses only the orthogonal copy-3 descent, with orthogonal norm 14649. The cached folded values of all three lower raw copies are zero at this prime, so restoring the raw norm converts the orthogonal value ((0,6584)) to ((0,40607)). The second uses the unchanged raw copy 0. The two searches use 5,388 folded packets each out of 10,918 literal packets, and 10,059,336 and 12,726,232 combined contraction moves, respectively. The whole run took 31.36 s and 438,763,520 bytes peak RSS. Eighteen candidates completed; two earlier 22000 direct setups failed highest-copy checks before contraction. No capped gauge was retried.

The unchanged target ((38327,34410)) has zero transverse discriminator. Its modular correction coefficients are ((41580,57639)); direct substitution checks both coordinates. The unit (36376cdot41334=55197mod65521) proves an exact common preimage, without interpreting the residue coefficients as rational numbers. The two appended rows follow row 63 in pivot order, so returning to natural row order is an even permutation. The pivot recipe consists of the preserved 62 genuine columns and these two normalized gauges, with the exact coefficient expression (M_{64}^{-1}y_{64}). This receipt does not unfold the two new columns on the old rows or decide any later coordinate.

[Arithmetic audit](p05_full32_metric_d9_genuine_fold_61_62_unit-20261203.json) · [Folded read and normalization ledger](p05_full32_metric_d9_genuine_fold_61_62_unit-20261203-ledger.json) · [Replay driver](../../../scripts/offshell11/p05_full32_metric_d9_fold_61_62_audit.py).
