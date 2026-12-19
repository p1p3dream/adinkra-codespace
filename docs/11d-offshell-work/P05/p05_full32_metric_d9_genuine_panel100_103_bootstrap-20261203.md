# Fixed-pair metric correction: final four inherited residuals

The single continuation from the [verified 100-row carry](p05_full32_metric_d9_materialized_100_weyl_roster_audit-20261203.md) completed all **400** selected cells on the final four natural rows. No earlier cell was recomputed. The natural 100-row determinant is **5055** modulo 65521.

| Natural row | Literal target | Inherited witness | Target minus witness mod 65521 |
|---:|---:|---:|---:|
| 100 | 0 | 33340 | 32181 |
| 101 | 3665 | 47779 | 21407 |
| 102 | 0 | 37693 | 27828 |
| 103 | 0 | 30211 | 35310 |

The [independent arithmetic audit](p05_full32_metric_d9_genuine_panel100_103_bootstrap_audit-20261203.json) rebuilt the natural 100-square from the saved matrices, multiplied the same raw witness on all 104 rows, and independently checked the final Schur eliminator. The nonzero residual rules out extending this witness unchanged; by the unit determinant it also rules out any reweighting of just these 100 selected columns modulo 65521 that preserves the first 100 targets. No unselected column was projected on these four rows. This is not a characteristic-zero nonmembership certificate for the full generator list or a result on any candidate carrier.

[Selected cross receipt](p05_full32_metric_d9_genuine_panel100_103_bootstrap-20261203.json).
