# Neither-pure (2,2): reversal rigidity at the eight shared-response boundaries

Scope: the eight rational joined-rank-three boundary residues from the [graph-pivot screen](p05_doublet_carrier_rank4_both_two_nonpure_join_drop-20261202.md), with their unit response and middle pivots. This is an exact constraint on any characteristic-zero deformation at these residues, including in ramified extensions. It does not assert vanishing of the deviation scales or existence of a lift.

## The simultaneous reversal is an involution of the equations

On physical outer rows let R exchange the two middle-to-outer responses, so R=J⁻¹ swap J. The literal identities show that R swaps the two slots and the two graph owners with a minus sign on the graph read, while it swaps the outer-channel middle read without that sign. Corrected outer baselines and invisible correction maps agree after swapping sides and reversing channel order. The actual middle coframe is −I.

Let sigma negate the middle part of a profile normal and leave its graph part fixed. In the common normal and pivot charts, simultaneous reversal sends

    (n_L,n_R) -> (sigma n_R, sigma n_L),
    (Gamma_L,Gamma_R;s_L,t_L,s_R,t_R)
      -> (−Gamma_R,−Gamma_L;s_R,t_R,s_L,t_L).

The response rows exchange with the same pivot normalization. The middle deviation direction on the new side is the old partner's direction, since its sign change cancels on pivot normalization. On H this swaps the two canonical row labels in the common outer target, leaving the paired TN image unchanged. On a transverse row, keep m fixed: the joined middle graph responses from the transformed offsets are the old responses exchanged, so the pinned outer row is R of the old one. The target deviation d_i exchanges with its partner because its normal equation sees both the actual coframe minus sign and sigma. The paired target and TN-kernel comparisons are therefore preserved. The common product is unchanged on the reciprocal equation. These checks apply to the full homogeneous equations, with no inverse of the joined graph and no assumption that the scale product is a unit.

## Unit tangent test forces exact symmetry

Each of the eight residues is fixed by this involution in the projective offset/scale chart. For six the Jacobian of the full local system has rank 25 in 25 coordinates. For the other two it has a one-dimensional kernel, and the derivative of reversal acts as +1 on that kernel. The receipt computes this derivative in the normalized projective chart, including the derivative of its denominator.

If an exact local solution and its reverse were distinct, take their difference at its first nonzero valuation. The leading difference belongs to the kernel of the residue Jacobian because both points satisfy the same equations. Reversing once more negates that difference, so it must be a −1 eigenvector. No such eigenvector exists at any of the eight residues. This argument works over a complete extension with a discrete valuation, even if its uniformizer is not 13; it is not a finite-digit argument.

Thus every genuine deformation at these residues has

    n_R = sigma n_L,    h_R = h_L,
    Gamma_R = −epsilon Gamma_L,
    s_R = epsilon s_L,    t_R = epsilon t_L,

where epsilon is the projective reversal sign fixed by the residue. The sign in the last two identities is the same: reversal does not itself force t_L to vanish.

## The exact residual calculation reduces to three normal coordinates

The fixed chart has one four-entry projective normal and ten linear offset/scale entries (one 2×4 offset and two scales). The restricted 28-row linear system has a unit nine-minor at every residue. Therefore any local projective solution must be the unique line obtained by the corresponding nine-square solve. Substitute this line in the remaining linear and cleared transverse equations over the three normalized normal coordinates. The explicit scale test there is now s_L t_L nonzero; the reciprocal equality is automatic under the fixed symmetry.

This is a precise reduction of the eight remaining cases, not an exclusion of their symmetric deformations. In particular it supersedes treating the two rank-24 cases as arbitrary asymmetric or ramified escape directions. No rule for the other residue fields or pivots follows.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_join_boundary_reversal.py) · [Reversal rigidity receipt](p05_doublet_carrier_rank4_both_two_nonpure_join_boundary_reversal-20261202.json).
