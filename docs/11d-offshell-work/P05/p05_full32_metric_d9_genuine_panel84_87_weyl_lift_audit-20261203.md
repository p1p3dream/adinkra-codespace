# Direct Weyl 42000 gives a literal natural 86-row carry

The new row-84 functional annihilates direct Weyl 41000 copy 0. This was checked with the full top subtraction, using its two saved weighted top reads only for their known linear combination. The shared adjoint matched the independently cached **27035** orientation control from selected copy 1.

The two direct Weyl 42000 copies are a distinct source from the capped full-quadric 42000 run on row 83. Their projected columns are:

| Natural row | Copy 0 | Copy 1 |
|---:|---:|---:|
| 84 | 47479 | 4899 |
| 85 | 14886 | 35966 |
| 86 | 44699 | 17092 |
| 87 | 13787 | 26691 |

All arithmetic is modulo 65521. Both direct copies use the existing unit-normalized highest lifts; no highest solve, old source or selected cross was repeated. The four projected axes were each read with a shared signed adjoint across the two rights, and prospective pivots were checked against their newly materialized raw top vectors and lower prefixes. The largest transaction used **6,569,098 moves**.

The row-84 pivot gives natural unit **49189** with new coefficient **1741** and the same literal target on rows 0 through 84. The first two projected rows have determinant **19771**, giving natural unit **55898** and new coefficients **36384, 27516**. The resulting literal common substitution was checked on **every row 0 through 85**. The unit and the characteristic-zero highest lifts certify that prefix; they say nothing about the untested image.

The tested projected rank is **2**, target-augmented rank **3**. On the two verified new pivots the remaining target residual in natural rows **86, 87** is **(60528, 15896)**. The first separating functional on the original 84..87 order is **(1534, 63253, 1, 0)**; it kills both projected columns and reads **60528** on the target. There is no modular fit on this tested span for all 88 rows.

[Initial row-84 read](p05_full32_metric_d9_genuine_row84_weyl_functional-20261203.json) · [Two-column literal lift](p05_full32_metric_d9_genuine_panel84_87_weyl_lift-20261203.json) · [Independent arithmetic audit](p05_full32_metric_d9_genuine_panel84_87_weyl_lift_audit-20261203.json).
