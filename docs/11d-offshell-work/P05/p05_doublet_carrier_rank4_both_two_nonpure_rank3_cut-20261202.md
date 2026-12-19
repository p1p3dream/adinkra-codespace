# Neither-pure (2,2): no joined-rank-three lift on the normal diagonal

Scope: fixed c=0, total and visible rank four, original graphs (2,2), common middle rank two, TN-free, both probe lines non-pure. This tests actual paired outer compatibility on H at joined graph rank three, not transverse rows or the shared metric.

Use the full normal diagonal y=A x from the [rank-drop preflight](p05_doublet_carrier_rank4_both_two_nonpure_rankdrop-20261202.md). On it both response matrices have rank three, both normal middle parts are nonzero, both graph tables G_i have rank two and their join T=[G_L G_R] has rank at least three. For each of the 16 adjugate-row choices reconstruct the two response representatives, form the two graph tables in common channel order and impose det T=0. A zero adjugate row is allowed; because each response matrix has rank three, at least one pair represents the true responses. Thus the combined determinants and the two profile quartics cut out the actual joined-rank-three normal locus on this diagonal.

At 1009 with i=469 the x3=0 locus has affine cone dimension zero, so no projective points occur there. The affine chart x3=1 has length 96 and a triangular basis given by a square-free monic eliminant in x2 and polynomial expressions for x0 and x1. The four factors have degrees 5, 5, 13 and 73. The receipt includes the full coordinate reconstruction and does not rely on sampled roots.

## A four-square before TN compatibility

At each point let ell generate the left null space of T. With the actual non-pure deviations t_i z_i and the normalized middle-coordinate functionals, the two paired outer conditions on H have the form

    O = G_L Gamma_L + Y_L = G_R Gamma_R + Y_R,
    Y_i = s_i A_i h_i − t_i C_i,
    s_i t_i = 1.

Here O is the same common TN outer table for both sides, h_i is the response, and C_i uses only the invisible correction on its own generator, in the actual paired channel order. Applying ell eliminates both graph offsets and O:

    ell(Y_R − Y_L) = 0.

The transpose of the table of four scale rows has columns −ell A_L h_L, ell C_L, ell A_R h_R, −ell C_R in order (s_L,t_L,s_R,t_R). Its determinant is nonzero in each of the four residual fields. Both response-kernel pivots, the middle normalizations and the rank-three graph pivot are units. Thus the only scale tuple on the diagonal is zero, which cannot satisfy the reciprocals. There is no need to add the remaining TN equations or inspect the rank of the reshaped common graph direction at these points.

## What lifts to characteristic zero

The profile and determinantal equations are projective, so every characteristic-zero point of this joined-rank-at-most-three diagonal cut specializes into the finite special fibre just checked. The units certify the rank-three response and graph charts and the rank-four scale obstruction at each lift. The obstruction is open relative to the closed joined-rank-at-most-three incidence near each such point. Hence even the normal closure of the compatible joined-rank-three stratum misses the diagonal. Every projective normal subvariety of dimension at least three meets this diagonal by the multidegree argument in the rank-drop preflight. The joined-rank-three feasible normal closure therefore has dimension at most two.

## The adjacent rank-four boundary is also disjoint

When T is invertible, clearing the graph-offset denominators gives the four-scale matrix from the TN right-kernel test on

    (det(T) I − G_L adj(T)_top) Y_L + G_L adj(T)_top Y_R.

This is polynomial in the local response and direction charts even where det T=0. At a rank-three point adj(T) is a nonzero scalar times v ell, with v the right null column. The expression then becomes that same nonzero scalar times u ell(Y_R−Y_L), with u=G_L v_L. The checker also verifies that the two-by-two reshape of u is nonsingular at every one of the 96 residual points. Since the joined halves of the TN right-kernel frame are invertible, the map from the four entries of ell(Y_R−Y_L) to the four TN equations is invertible there. This gives a unit determinant for the cleared rank-four scale matrix at all rank-three diagonal points, not just failure of reciprocal normalization on those points.

Consequently the rank-four feasible closure cannot meet the diagonal at these graph pivots either. The rank-four points of the diagonal and their closed reciprocal incidence still need testing, so no dimension-two bound for the full feasible image follows yet. No metric fit or transverse lift is claimed.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rank3_cut.py) · [Whole-diagonal receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank3_cut-20261202.json).
