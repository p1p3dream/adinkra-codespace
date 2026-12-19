# Natural 83-row Weyl unit; row 83 remains open

The two genuine Weyl 41000 copies give a **unit minor of 62750 modulo 65521 on natural rows 0 through 82**. This certifies characteristic-zero surjectivity for those 83 observations, not for the full source comparison. The carry through row 80 was unchanged. The archived row 82 was reused, not recomputed.

| Natural row | C1 | C2 | C2 − 20143 C1 | r − 56874 C1 |
|---:|---:|---:|---:|---:|
| 81 | 15953 | 16605 | 55831 | 8268 |
| 82 | 22165 | 9501 | 0 | 0 |
| 83 | 54839 | 21539 | 18101 | 60283 |

Rows 81 and 82 are in that order: the two-by-two determinant is `-22165*55831 = 1012` modulo 65521. Multiplication by the carried unit 16507 gives 62750. The coefficients of the two original normalized columns are 44891 and 35417 on the pre-Weyl reduction. They fit both new pivot rows; the remaining residual is **34630** on row 83. Using 82 then 83 instead gives the alternative 83-row minor 7813, with row 81 omitted. Appending the target itself in natural order gives augmented determinant 28535; it is not a third generator. No literal 83-row carry was materialized for expanding the panel.

Both requested cross reads used a common Weyl frame and packet stream, and one left table and right transpose per row for both copies. An independent literal branch agreed with each left table. The charged work was 7,572,373 on row 81 and 7,549,036 on row 83. The ten tested 31111 columns stay retired on this three-row quotient at this prime only.

## Characteristic-zero lift

The [exact Weyl inventory](p05_full32_metric_b8_curvature_pilot-20261203.json) gives left multiplicity one and right multiplicity two at 41000. On the right the actual highest equations are those on
`ker(gamma-trace: Sym³(S) → V⊗S) ⊗ S ⊗ Weyl(V)`.
The trace uses the three literal cubic spinor pair contractions of the frame. Its independent 352-row unit minor is 33042; this justifies subtracting the complete vector-spinor character in the inventory. In symmetric pairs of two-forms the literal alternation constraint is Bianchi and the metric contraction is Ricci. In characteristic zero the fully alternating summand splits off, and the symmetric Ricci summand splits off by the metric curvature embedding. This gives the inventory's `Sym²(Λ² V) − Λ⁴ V − Sym² V` of dimension 1144 for the same constrained coordinates.

The right highest matrix has 3912 columns. Its archived determinant 31367 gives a rank-3910 pivot over the local coefficient ring at the selected split prime. The exact multiplicity forces rank exactly 3910 over the fraction field. Solving on that unit pivot with the two free coordinates gives integral lifts; the other rows vanish over the fraction field by rank equality. This lifts the whole residue kernel, not merely a nonzero vector. The left slice similarly has 152 columns, rank 151 and unit 24, agreeing with its exact exterior multiplicity one. The native Gram pivots 39441 and 43241 are units, so the archived normalization lifts by the same pivot operations. The frozen chart pivots, paired packet reduction and nonzero projection normalizations are the ones used in the reads. A nonzero determinant on their reductions cannot come from a zero characteristic-zero determinant.

## Attempt at one more direction

The remaining functional is `W83 − 13055 W81 − 65161 W82`. It kills both measured Weyl columns and all old pivots. On it the cheapest distinct high Weyl frame in the priced supported bank was 42000, with raw right slice 1656 and rank-1654 minor 28561. The left descent finished, including a nonzero literal branch check, and the **4504 nonzero dots are durable**. The left work and saved right-seed assembly used 14,891,505 moves; the right transpose hit the unchanged 15,000,000 cap before either column was read (first refused move 15,000,001). Peak RSS was 660,242,432 bytes. This is a move-cap blocker, not a zero column. The durable left table and highest binding support a different, cheaper right contraction without repeating the left descent. No 84-row result is claimed.

[Unit and lift audit](p05_full32_metric_d9_genuine_panel83_weyl_unit-20261203.json) · [Crosses](p05_full32_metric_d9_genuine_panel81_weyl_crosses-20261203.json) · [Row 81 dots](p05_full32_metric_d9_genuine_panel81_weyl_crosses-20261203-row81-dots.json) · [Row 83 dots](p05_full32_metric_d9_genuine_panel81_weyl_crosses-20261203-row83-dots.json) · [Independent direction attempt](p05_full32_metric_d9_genuine_panel83_weyl_finish-20261203.json) · [42000 dots](p05_full32_metric_d9_genuine_panel83_weyl_finish-20261203-dots.json) · [42000 highest binding](p05_full32_metric_d9_genuine_panel83_weyl_finish-20261203-binding.tgz).
