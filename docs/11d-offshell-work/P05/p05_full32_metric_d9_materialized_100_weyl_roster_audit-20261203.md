# Fixed-pair metric correction: verified natural 100-row carry

The literal 96-row carry had determinant 16026 modulo 65521. Its [384 selected crosses](p05_full32_metric_d9_genuine_panel96_99_bootstrap-20261203.json) give the target-minus-witness residual (11357,30347,53269,54612) in natural row order 96 through 99. No earlier cross was recomputed or changed.

## Projected selection

The [initial run](p05_full32_metric_d9_genuine_panel96_99_weyl_roster-20261203.json) formed the four new Schur rows from the literal carry. It evaluated all five rights of one 41111 left frame, sharing the adjoint work and comparing a nonzero signed branch against the literal expansion. Rights 0 and 2 raised the rank. The 42111 frame reached the selected-Gram work cap at row 96 before returning any coefficient. It remains unread, not zero.

The [continuation](p05_full32_metric_d9_genuine_panel96_99_weyl_roster_tail-20261203.json) retained both gains and selected 44000 and 42200 without rereading the earlier frame. The projected ranks with the target appended were 1/2, 2/3, 3/4 and 4/4 after the successive gains.

| Weyl highest type | Left/right copy | Native norm mod 65521 | Four projected coordinates | Correction coefficient |
|---|---|---:|---|---:|
| 41111 | 0/0 | 55307 | (29786,65256,19814,38937) | 23510 |
| 41111 | 0/2 | 16687 | (51163,64142,16568,13860) | 40862 |
| 44000 | 0/0 | 16474 | (43640,2826,40596,62960) | 61251 |
| 42200 | 0/0 | 49422 | (45375,26652,61198,21407) | 9029 |

This four-square minor is 22458 modulo 65521. Binding bundles and dot receipts retain the highest-copy IDs and exterior signs.

## Literal carry and scope

The [literal continuation](p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json) evaluated the top 42 and the next 54 raw entries of each new column. It recovered the final four raw entries by inverting the Schur row operation using those literal entries and the four measured projected coordinates. The [arithmetic audit](p05_full32_metric_d9_materialized_100_weyl_roster_audit-20261203.json) rebuilt each natural-order matrix and directly checked its determinant and full unprojected target product. The natural determinants at lengths 97, 98, 99 and 100 are respectively 29951, 51268, 9337 and **5055**. One common vector satisfies all 100 original target entries modulo 65521. The largest charged literal read was 1217882 moves, below the unchanged cap.

These are results on a fixed-pair correction chart, not a field/gauge carrier construction or a test of generic little-group irreducibility. The 100-row result alone does not decide the full 104-coordinate chart. No smaller invariant field/gauge subquotient is proposed by this calculation. The [independent generic veto](p05_full32_generic_little_group_test-20261204.md) applies separately to the unrestricted ordinary carrier and non-null Cartan pullback.
