# Row 70: one folded read gives a common natural 72-row square

The [previous carry](p05_full32_metric_d9_genuine_panel68_joint-20261203.md) uses rows 0 through 69 and row 71. Keep that square and read only the missing row 70 after eliminating the first 68 pivots. Its 20-support covector annihilates all 29 corrected kernel columns of the old square, including the last three gains, and reads 6380 on the remaining target. All reported residues are modulo 65521.

The folded exterior transpose agrees with the nonzero archived raw control 65129 for traceless 22111 pair (0,7); its corrected read is zero. On the two previously untested direct traceless 22111 pairs the corrected reads are 0 for (1,3) and **57018** for (0,3). The latter has raw folded read 8503 and uses the two archived top corrections in the ledger. The modular coefficient 49585 cancels the residual. The row-appended determinant is 4501; swapping rows 71 and 70 into natural order gives **61020**. A unit minor certifies a unique common characteristic-zero coefficient vector on this selected square; 49585 itself is only its modular coefficient.

Materialization commits 29 new literal cells for the selected column. The folded identity reconstructs the missing row 70 from those reads rather than reevaluating it. The independent audit reconstructs the full minor in both orders, verifies the raw top coefficient change is zero on the top equations, and verifies an actual quotient-output change of 6380 on row 70 and zero on all other selected rows. No source/top replay; no new cap.

[Independent audit](p05_full32_metric_d9_genuine_row70_unit-20261203.json) · [Fold and materialized carry](p05_full32_metric_d9_genuine_row70_unit-20261203-ledger.json).
