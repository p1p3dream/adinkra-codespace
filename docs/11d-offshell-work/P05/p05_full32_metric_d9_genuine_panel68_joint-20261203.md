# Panel 68 through 71: row 70 remains open

The materialized 68-row lift extends through **natural row 69** with unit **35480 modulo 65521**. Including row 71 gives a **71-row common exact lift** with unit **25482**. Row 70 is not covered by either certificate.

The old witness residual on ((68,69,70,71)) is ((6398,28434,6380,16566)). Three independent gains in the genuine symmetric-traceless sector are:

| Candidate | Quotient on the four new rows |
|:--|:--|
| Direct 22111, left 1, orthogonal right 4 | ((27651,58497,0,54160)) |
| (q_0h) 22200, left 1, raw right 0 | ((56110,28245,0,11222)) |
| (q_0h) 21111, left 0, raw right 0 | ((38142,44435,0,55100)) |

The direct column subtracts the actual old top response; scalar 22111 flattened copy 3 is its single nonzero correction at this prime, with coefficient 24720. The old 68 pivots all remain in the common minor. Subtracting the selected three-column lift gives ((0,0,6380,0)). The target-augmented unit on row 70 is **17559**, excluding the selected 71-column span only. The folded row-70 condition against the 68-pivot carry is unchanged by these new columns at the prime.

The panel completed 49 of 52 candidates. The 22100 (q_0h) left-0/raw-right-3 read hit its right-move cap; the 22111 (q_0h) left-0/raw-right-4 read hit its exterior cap, and its left-1 companion was not queued. Neither cap is used as an image bound. The panel used 239.99 s, 1,498,284,032 bytes peak RSS, and committed 336 literal cells. The audit retains both the contiguous 70-row carry and the noncontiguous 71-row square. No rows beyond 71 were evaluated, and no source or top reads were replayed.

[Panel audit and carries](p05_full32_metric_d9_genuine_panel68_joint-20261203.json) · [Literal and projected ledger](p05_full32_metric_d9_genuine_panel68_joint-20261203-ledger.json).
