# Signed transport of the frozen fit and the first inequivalent sextuple

The frozen 12-column fit transports to **1146 distinct rows** under the certified signed subgroup. These are not all of theta nine. The first inequivalent no-(	heta^5) sextuple orbit was then tested completely. Its prescribed source vanishes on all **1092** rows, but the same coefficients give **96 nonzero values**. An exact quotient row annihilates all twelve columns after eliminating the saved pivots, while reading (22989149i/99285900) on the enlarged source.

## Full signed subgroup used for coverage

Generate a finite signed Spin(9) subgroup from the eight (Gamma_2Gamma_j) and the 42 literal signed-monomial double plane rotations. Closing the group on the signed active half gives order 688,128 in 9,633,792 transitions; 14 of the 50 input generators suffice. The whole matrix is recovered uniquely from this half because the generators are orthogonal and commute with (C). The generator checks bind their signed vector actions, both longitudinal slashes and (C). They also verify the full 45,104 and 208 supported entries of the two momentum-linear arrows per retained generator. Covariance of the downward arrows uses the earlier Lie-generator receipt. This proves the indicated finite-group coverage, not maximality in the full little group.

The stabilizer of the (a) and (v) lines within this group has 384 elements. It preserves the M-free active set and fixes index 5 as a coordinate. In this stabilizer the phases on (a) and (v) are each (pm1); all four combinations occur 96 times. In particular the (a)-phase contributes its fourth power, which is 1. The remaining transport sign is the (v)-phase times the literal signed exterior permutation. The first sextuple has stabilizer orders 128 **setwise**, 64 fixing each index, and 8 fixing each of its six coordinate vectors with sign (+1). Its orbit therefore contains three sextuples. Each full 364-row slice transports, giving 1092 rows. The three prior cross-sextuple rows add 24, 6, and 24 distinct rows, for **1146** total. The old same-sextuple rows add no further distinct rows. These counts use exact signed permutations throughout, not a signed-at-random control.

## New orbit test without changing coefficients

Preselection used no source or candidate coefficients. Choose the first lexicographic sextuple without index 5, outside the covered rows, with at least one active triple not forced zero by the signed stabilizer. The choice is ((0,1,2,3,4,6)); its partner sextuples are ((1,3,8,10,12,14)) and ((1,3,9,11,13,15)). Because the source is (-	heta^5 y_8), its coordinate vanishes identically in every row of this orbit. No (Phi_1) source evaluation is required.

On the base sextuple the sign screen forces 320 of 364 rows to zero and leaves ten active orbit representatives covering the remaining 44 rows. All twelve columns were evaluated exactly on those representatives, using the existing eight vector weight trees with no extra weights needed. The archived coefficients were substituted without change. Six base representatives fail, covering 32 rows per sextuple, so 96 of the 1092 transported rows fail and 996 match. No other sextuple orbit was evaluated.

The first failing word is ((0,1,2,3,4,6;17,24,29)). Its source is zero and the frozen witness evaluates to (-22989149i/99285900). Let (R_*) denote this row and (R_p) the earlier exact pivot rows in order ((0,2,1,4,5,9,19,12,13,15,18,20)) on their fixed 21-row numbering. Define (L=R_*-sum_j b_jR_{p_j}), with
[
 246749101 b=igl(-93223606i,0,186447212,-176519829i,
 -40652142,165022662,0,2487522725i,-2387872192,1916235572,
 -78644099i,14579507igr).
]
Independent Gaussian substitution verifies that (L) annihilates all twelve tested columns and has the stated nonzero source value. This proves nonmembership in that twelve-column span **jointly with the saved pivots**, not nonmembership in the complete (C_{10}) domain. No new fit, cap increase, earlier top calculation, or additional source read was made.

The calculation took 9.71 seconds and used 364,363,776 bytes peak RSS. [Exact receipt](p05_full32_metric_c10_inequivalent_sextuple-20261203.json) · [Stabilizer words](p05_full32_metric_c10_inequivalent_sextuple-20261203-stabilizer.txt) · [Substitution audit](p05_full32_metric_c10_inequivalent_sextuple-20261203-audit.json) · [Checker](../../../scripts/offshell11/p05_full32_metric_c10_inequivalent_sextuple.py).
