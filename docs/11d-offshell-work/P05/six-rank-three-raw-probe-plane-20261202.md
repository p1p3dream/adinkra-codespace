# Both raw six-probe projections must have rank two

On the fixed rank-three, c=0 branch with both original graph mismatches at most one, the raw six-probe projection alone has rank two on **each** side. The augmented rank-two result by itself did not ensure this: a graph column might have supplied the second direction.

Fix either raw side. Write Q for the common rank-three visible adjoint and split R = E T0^{-1} into its three six-row blocks R_a. Rank zero of the stacked raw probe map would force Q=0 by invisible elimination. If its rank is one, its three channel blocks have the form D_a=q_a y with the same nonzero six-entry row y. Elimination gives Q=[q_0,q_1,q_2] stack_a(y R_a), and the joined coefficient is invertible because Q has rank three.

For each graph side j, let the three two-column graph adjoints be Delta_{j,b}. Original mismatch at most one supplies a nonzero column h_j of length two annihilated by every Q Delta_{j,b}. Cancelling the invertible coefficient yields y R_a Delta_{j,b} h_j=0 for all nine channel pairs. Multiply the nine left equations by each component of h_right and the nine right equations by each component of h_left. These 36 linear equations annihilate the 24-entry tensor h_left ⊗ h_right ⊗ y^T. For either choice of raw side the coefficient matrix has full column rank 24 over Q(i), contradicting the nonzero tensor. No affine normalization of either line is needed.

Rank at most two follows from the [augmented bound](p05_doublet_carrier_rank3_probe_augmented_floor-20261202.md). Hence every surviving augmented two-plane projects injectively onto its raw probe plane and is a graph over that plane. This does not decide whether the two sides admit a common visible three-plane, a shared metric or closure.

[Exact checker](../../../scripts/offshell11/p05_six_rank_three_raw_probe_plane.py) and [two pinned nonzero minors](six-rank-three-raw-probe-plane-20261202.json).
