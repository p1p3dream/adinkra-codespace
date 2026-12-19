# Neither-pure (2,2): a saturated unit ideal on the rank-six pinned-profile charts

Scope: the regular TN-free neither-pure H chart for the fixed c=0, total and visible rank-four returns, using the pinned transverse quotient. This calculation tests the eight outer normals jointly for both middle generators, together with the H TN equations. It gives an exact unit ideal on the amplitude-rank-four, projected-correction-rank-two opens. It does not compute the normal dimension on the complementary rank-one or lower-rank charts.

## Factor both amplitude columns before elimination

Write

    M = [M_sL, M_tL, M_sR, M_tR]

for the 12×4 matrix of the four H TN rows and eight pinned outer normals. On the invertible joined graph chart the amplitude columns factor exactly as

    M_sL = B_L lambda_L,    M_sR = B_R lambda_R,

where lambda_i is the opposite graph-offset coefficient in the amplitude-only solve. This is the identity used in the [axis deformation proof](p05_doublet_carrier_rank4_both_two_nonpure_axis_deformation-20261202.md), now retained for both columns at once. The H output uses the opposite graph coefficient times the active response row, and the pinned profile sees only the companion physical row weighted by that coefficient. The canonical H row itself contributes zero to the pinned normals.

Set B=[B_L B_R] and D=[M_tL M_tR]. The equations are B u+D t=0 with u_i=s_i lambda_i and t=(t_L,t_R). First treat u as free; an exclusion of this relaxed system applies to the original one. Choose a unit four-minor of B and write the selected rows as [U V]. On either of two remaining rows write [W Z]. Fraction-free elimination gives the projected correction equations

    C t = 0,    C = det(U) Z − W adj(U) V.

Use all eight remaining rows of the full projected correction matrix. On any two-row pivot with det C nonzero, adj(C) applied to those two residual equations gives det(C) t. This writes det(C) t_L and det(C) t_R as exact linear combinations of the original H and pinned-profile equations. The checker verifies both polynomial elimination identities over characteristic zero.

## The localization and its exact consequence

The H chart inverts the normal coordinate normalizations, the selected response minors and free coordinates, the middle deviation pivots, the joined graph determinant, and the selected projective scale pivot where a scale line is used. The additional elimination pivots are det U and det C. Finally invert p=s_L t_L=s_R t_R. Since p is a unit so is t_L, and the displayed identity puts 1 in the localized ideal. Equivalently the ideal saturated by the product of those pivots and p is the **unit ideal**. This is not a modular emptiness inference. There is no survivor on this chart for which paired-target, TN-kernel, or metric equations need testing.

The conclusion is precisely scoped to rank B=4 and projected correction rank two. The same construction works with any admissible pivot rows, so it excludes the union of those opens; it does not assert every H-feasible component meets them.

## Exact smaller test on the rank-one complement

Keep rank B=4 and impose all projected correction minors for rank one. If one correction column is zero and the other nonzero, the equations force a forbidden zero deviation scale. Otherwise choose a unit entry in the second column, solve t_R=r t_L, and retain every projected row to certify the ratio. Normalize t_L=1. Reciprocity gives a single shared amplitude omega:

    t_R=r,    s_L=r omega,    s_R=omega.

Solve U u=−(V_L+r V_R) once. It remains to require u=omega(r lambda_L,lambda_R). On a unit entry of the vector on the right, solve for omega and impose every remaining proportionality row, with omega and r nonzero. If both lambda columns vanish there is an expanded amplitude fibre instead; it is not deleted. Only after this test passes do the two paired-target and TN-kernel equations need to be imposed, before recovering shifts. The rank-one saturation and its dimension have not yet been computed. Projected correction rank zero, lower rank of B, earlier bad pivots and expanded response fibres are separate.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_pinned_saturation.py) · [Exact localized identity receipt](p05_doublet_carrier_rank4_both_two_nonpure_pinned_saturation-20261202.json).
