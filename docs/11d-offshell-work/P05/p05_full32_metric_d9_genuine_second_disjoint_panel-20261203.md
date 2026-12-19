# Second disjoint panel: extend the prefix through row 60

Following the [folded row-59 repair](p05_full32_metric_d9_genuine_row59_unit-20261203.md), the next fixed panel was rows (60,61,62,63). The genuine common prefix extends **through row 60** with unit **30963 mod 65521**. Including row 63 as a noncontiguous row gives a **62-row common lift**, with unit **36376**. Neither certificate includes rows 61 or 62.

The residual of the 60-pivot lift on the four-row panel is ((15114,38327,34410,53865)). Two additional genuine columns supply these quotient reads in the same order:

| Candidate | Quotient reads |
|:--|:--|
| Scalar 22000, (q_0h_+), copies ((0,0)) | ((0,0,0,52838)) |
| Direct symmetric-traceless 22211, left 0 and orthogonal right 5 | ((34754,0,0,29404)) |

The direct column uses the archived top interpolation and subtraction on the literal quotient rows. Its top correction vanishes modulo the prime only. The new columns fill the two independent directions at rows 60 and 63. Subtracting their common fit leaves ((0,38327,34410,0)). Augmenting the selected 62-column span by the target on row 61 or row 62 gives units 27114 and 50497 respectively. These exclude that span, not the entire genuine image on those rows.

On this panel, 51 of 54 candidate IDs completed. Symmetric-traceless 22100 (q_0h), raw copies ((0,3)), reached the right-descent cap by one move; 22111 (q_0h), raw copies ((0,4)), reached the exterior cap and its ((1,4)) copy was left unrun. The panel took 203.88 s and 1,404,043,264 bytes peak RSS with unchanged caps. All 312 new literal cells are in the ledger. The audit preserves both the contiguous carry and the noncontiguous 62-row square, including raw-copy IDs and modular witness coefficients. No panel beyond row 63 was launched after rows 61 and 62 remained unresolved. No source, atlas or top reads were replayed.

[Arithmetic audit and carries](p05_full32_metric_d9_genuine_second_disjoint_panel-20261203.json) · [Literal and projected ledger](p05_full32_metric_d9_genuine_second_disjoint_panel-20261203-ledger.json) · [Run logs](p05_full32_metric_d9_genuine_second_disjoint_panel-20261203-input.tgz).
