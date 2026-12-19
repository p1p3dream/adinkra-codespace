# Neither-pure (2,2): no nonzero-scale deformation at the rational amplitude axes

Scope: fixed c=0, total and visible rank four, TN-free and neither-pure, with rational normal reduction over the split prime 13, nonzero normal middle parts, both response pivots of rank three and invertible joined graph on reduction. This settles the previously unresolved 3,176 amplitude-axis boundary residues on that chart, not the unrestricted complex normal locus.

## Factor the active column before doing the local test

Let M be the 12×4 matrix consisting of the four common H TN rows and the eight pinned transverse outer-normal rows, in scale order (s_L,t_L,s_R,t_R). Near the left amplitude axis write the scales as (1,bd,b,d). This uses reciprocal equality exactly. At a specialization to that axis, both b and d reduce to zero.

On the active axis alone, write the two solved offsets as g_L h_L and lambda h_L, with lambda a two-entry column on the opposite graph. The factorization below is valid for every normal point of the good-pivot chart, even when lambda is not zero.

- The common H target contributed by the active scale is (G_R lambda) h_L. Applying the literal right-kernel frame to its paired channels gives a linear map on lambda.
- The pinned physical outer row contributed by the active scale is a sum of the canonical row (h_L,0)J and the companion (0,h_L)J. The canonical row contributes zero to the four outer normals. The coefficient of the companion is the actual right middle graph row applied to lambda. Thus the pinned profile residual is also a linear map on lambda.

Combining these two maps gives a 12×2 matrix B and the exact identity M_sL=B lambda. At the right axis the roles of the two sides exchange; the middle coframe is retained in B. The checker tests the signed identities at the two existing non-axis H witnesses as well.

The full linear equations at any candidate specializing to the left axis can therefore be written as

    [ B | M_sR | M_tR + b M_tL ] (lambda_0,lambda_1,b,d)^T = 0.

Every coefficient is regular at the selected pivots. At the axis residue the last column reduces to M_tR. There is no division by b or d. A unit four-minor of [B | M_sR | M_tR] proves the lifted matrix has full column rank, forcing lambda=b=d=0 in characteristic zero. In particular this excludes nonzero scales with arbitrarily high valuation; it is not just a tangent-space or first-order exclusion. The right axis uses the same identity with its own partner columns.

## Complete coverage and remaining scope

The checker reconstructs the axis list from the [side-profile rank characterization](p05_doublet_carrier_rank4_both_two_nonpure_axis_profile-20261202.md), verifies its index digest, and finds a unit four-minor for every one of the 1,588 residues on each axis. No axis residue admits a nonzero-scale deformation in the good-pivot chart. No quadratic transverse test or metric is needed for this deformation obstruction.

Together with the [rational residue screen](p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue-20261202.md), this excludes all regular candidate lifts whose normal pair reduces to F13 and whose response and graph pivots stay good, including nonunit scale products. The earlier 226 response-rank exceptions and 4,171 joined-graph-rank exceptions are not covered, nor are zero middle normal reductions or non-rational normal residue fields. A complex lift need not have a rational reduction at this prime. The global off-diagonal question therefore remains open.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_axis_deformation.py) · [Unit-minor receipt](p05_doublet_carrier_rank4_both_two_nonpure_axis_deformation-20261202.json).
