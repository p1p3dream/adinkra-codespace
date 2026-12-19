# Rows 80 through 83: the complete old-witness residual

The original 128 committed cells are unchanged. The missing-only continuation supplied the remaining **24 literal kernel cells**. For each natural row, a pruned exterior pass followed by the literal Gram and right transpose recovered two-form 31100 left 0/right 2. The same shared vector reproduced the committed 31100 right-0 control. One analogous pass per row recovered all four individual right copies of 31110 left 1. The remaining direct scalar 21111 copy 0 has raw value zero on these four new rows, with its native norm unchanged.

The full witness separates as follows, modulo 65521:

| Row | Target | Raw kernel sum | Raw weighted top sum | Old witness | Target minus witness |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 80 | 0 | 10964 | 58051 | 3494 | **62027** |
| 81 | 1107 | 11280 | 59680 | 5439 | **61189** |
| 82 | 0 | 15903 | 63932 | 14314 | **51207** |
| 83 | 13059 | 23116 | 38344 | 61460 | **17120** |

All 41 nonzero raw top coefficients are included, with the carry top subtractions counted exactly once. The audit reconstructs each factored top coefficient matrix, verifies the raw sums and target subtraction, and checks that the corrected old-kernel block (K) satisfies (LG=K) for the stored elimination (L) and natural 80-row bottom square (G). The seven required individual top readouts are included in the existing scalar pass. No candidate was evaluated and no extension beyond the natural 80-row unit **27220** is claimed.

The largest weighted top group used 3,186,185 counted moves; the largest shared 31110 pass used 3,139,941. All transactions stayed under the existing 15-million cap. The first row's five completed kernel cells were resumed from the saved checkpoint after fixing a missing scalar transpose call; they were not recomputed.

[Audit and corrected elimination](p05_full32_metric_d9_genuine_panel80_missing_recovery-20261203.json) · [Ledger](p05_full32_metric_d9_genuine_panel80_missing_recovery-20261203-ledger.json) · [Initial kernel checkpoint](p05_full32_metric_d9_genuine_panel80_missing_recovery-20261203-kernel-checkpoint.json).
