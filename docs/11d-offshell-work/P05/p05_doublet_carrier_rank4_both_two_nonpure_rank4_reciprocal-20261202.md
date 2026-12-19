# Neither-pure (2,2): the feasible normal closure has dimension at most two

Scope: fixed c=0, full total and visible rank four, original graphs (2,2), common middle rank two, TN-free and neither probe line pure. This is an obstruction on H, the two-dimensional common-middle kernel. It is not a transverse lift, metric obstruction, or total exclusion.

On the normal diagonal y=A x, the [degree-62 determinant scheme](p05_doublet_carrier_rank4_both_two_nonpure_rank4_divisor-20261202.md) includes every joined-rank-four H candidate and all its possible diagonal pivots. At 1009, i=469, the complete special fibre has length 992, including multiplicity. The radical has length 555, all in the chart x3+x0+3x1+5x2=1. Its lexicographic basis is triangular: one square-free eliminant in x2 and one polynomial each fixing x0,x1. Infinity is empty. The receipt includes the lexicographic data and covers all 34 irreducible residual fields.

At every residual field, reconstruct the actual two response lines and middle deviation directions by nonzero pivots, rather than retaining the possibly vanishing adjugate rows from the global determinant enclosure. Both response ranks are three, and the joined graph is invertible at every point of this enclosure. With each deviation direction normalized at its own nonzero pivot, build the paired four-scale matrix S on (s_L,t_L,s_R,t_R), keeping a single common TN table. The field tests give:

| Rank of S | Points counted over the algebraic closure | Result |
| --- | ---: | --- |
| Four | 75 | No projective scale vector |
| Three | 480 | On the unique kernel line, s_L t_L−s_R t_R is nonzero |
| At most two | 0 | No additional case |

All pivots and nonzero quantities are recorded. The rank-four cases are artifacts of the single polynomial representative in the enclosure. The rank-three test is on the closed homogeneous reciprocal equation, not just on its nonzero-product open set. It therefore rules out zero-product boundary scales as well. At a point passing a rank-three pivot, the same three equations define the local scale line; testing the homogeneous quadratic there gives an open exclusion even if the full scale matrix acquires rank four nearby.

## Characteristic-zero closure bound

The determinant enclosure on the diagonal is projective, and every characteristic-zero candidate or boundary point specializes into the complete reduced support just checked. Normalization denominators and graph and response pivots are units; the nonzero scale minor or reciprocal residual is a unit as well. Consequently every joined-rank-four point of the diagonal has an open neighborhood in the normal incidence where a compatible scale cannot occur. The [joined-rank-three certificate](p05_doublet_carrier_rank4_both_two_nonpure_rank3_cut-20261202.md) gives the same open failure at every graph boundary, including failure of the denominator-cleared rank-four matrix there. The earlier [rank-drop preflight](p05_doublet_carrier_rank4_both_two_nonpure_rankdrop-20261202.md) excludes lower response and graph ranks on the diagonal itself, so no additional pivot branch can specialize there.

Thus the projective closure of the H-feasible normal image misses the full diagonal. Every projective normal subvariety of dimension at least three meets that diagonal: after taking an ample section to dimension three, its nonnegative codimension-three multidegrees pair positively with the diagonal class. The feasible normal closure has dimension at most two. The conclusion is about the normal image; expanded response fibres on lower-rank strata have not been counted. The residual two-dimensional-or-smaller locus is not excluded.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rank4_reciprocal.py) · [Residual field receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank4_reciprocal-20261202.json).
