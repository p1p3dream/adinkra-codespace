# Rows 64 and 66 complete the first 68 coordinates

The selected genuine image admits a common characteristic-zero lift on rows **0 through 67**, preserving rows 65 and 67 and all earlier constraints. Its determinant is **30334 modulo 65521** in the appended row order (0,ldots,63,65,67,64,66), or **35187** in natural order. The sign change is three transpositions.

Use only the two fixed Schur rows ((64,66)) against the 64-pivot carry. The two later pivots vanish there at this prime, so those functionals do not change when passing to the 66-row carry. The literal covectors share just six quotient inputs: rows (53,56,58,61,64,66). Fifty-six cached candidates verify the signed projection.

The target stays ((40597,33455)), and the two new (q_0h) gauges in the symmetric-traceless sector are:

| Gauge | Normalization | Quotient ((64,66)) | (q_{66}-63782q_{64}) |
|:--|:--|:--|--:|
| 31110, left 1, raw right 1 | Orthogonal norm 58929, restored raw norm 18298 | ((4317,48850)) | 21198 |
| 31111, left 0, raw right 0 | Raw norm 58300 | ((59714,46398)) | 38259 |

Both adjoints fold only the two covectors before exterior descent. For 31110, the same adjoint also pairs with left copy 0 and reproduces the cached raw control ((0,0)) after normalization. The first and second candidates used 13,291,569 and 12,509,802 combined moves, respectively. The 31110 raw right-2 right descent encountered a cap; no value from it was used, and its partner was not requeued.

The quotient determinant is 34010. Multiplying by the sealed 66-unit 48503 gives 30334 in appended order. The modular coefficients ((27419,50401)) substitute on both rows; the nonzero unit certifies the exact common lift with no interpretation of modular coefficients as rational values. The folded job took 29.06 s and 279,773,184 bytes peak RSS. The exact source ledger was unchanged. These files certify the first 68 coordinates; literal materialization for the next panel is separate.

[Replay audit](p05_full32_metric_d9_genuine_fold_64_66_unit-20261203.json) · [Folded ledger](p05_full32_metric_d9_genuine_fold_64_66_unit-20261203-ledger.json).
