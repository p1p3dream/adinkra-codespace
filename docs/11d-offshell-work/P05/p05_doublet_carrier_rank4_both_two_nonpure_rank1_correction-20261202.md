# Neither-pure (2,2): eliminate all scale variables on the recoverable rank-one correction chart

Scope: the regular neither-pure H chart, with the four-row amplitude pivot U of the [rank-six test](p05_doublet_carrier_rank4_both_two_nonpure_rank6_chart-20261202.md) invertible and both deviation columns nonzero in the rank-one quotient. This is an exact algebraic elimination over Q(i), not a dimension estimate for the resulting normal ideal.

Let C_L,C_R be the eight-entry deviation columns after quotienting the 12-row H and pinned-profile system by the four amplitude columns. Choose a row j with both correction entries nonzero. Normalize t_L=1, set r=−C_L,j/C_R,j and solve t_R=r. The seven remaining rows of C_L+r C_R must vanish. No independent sign or amplitude estimate is made.

Use the selected four H rows to recover the unique relaxed offset coefficients

    u = −U⁻¹(V_L + r V_R).

The actual offsets obey u_L=s_L lambda_L and u_R=s_R lambda_R, where each lambda is the actual two-entry opposite graph-offset direction. The reciprocal equation gives s_L=r s_R. Thus with omega=s_R and k=(r lambda_L,lambda_R), the exact condition is u=omega k.

On a unit entry k_q, recover omega=u_q/k_q and require u_q nonzero. The other three equations are

    k_q u_i − k_i u_q = 0.

This is an ideal equality in the localization after eliminating omega: subtract k_i times the selected amplitude row from k_q times each other row, and recover all original rows by substituting the selected quotient. In particular the normalized scale fibre is exactly one point wherever the resulting normal equations hold. It is not a free choice of two amplitudes.

## The exact residual algebraic blocker

The remaining normal equations on this chart are the seven projected correction rows, three amplitude cross-products, and the 20 paired-target and TN-kernel expressions for both pinned middle generators after substituting the recovered scales and offsets. The latter are the same cleared quadratic conditions before substitution. Saturate after clearing by the normal and response chart pivots, joined graph pivot, det U, both selected correction entries, k_q and u_q; these ensure the nonzero product r omega. A point of that saturated normal problem in the open chart would reconstruct the unique scale tuple and allow the common TN shifts to be checked. No such point or chart dimension is certified here.

If k is zero and u nonzero the amplitude test is inconsistent. If both are zero, omega remains a genuine extra fibre until the quadratic comparison; that branch is not covered by this elimination. A vanishing correction column, rank-zero correction, lower amplitude rank, response rank drops, or vanishing pivot lies outside this chart. The earlier rank-two correction opens remain excluded by their exact unit certificate.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rank1_correction.py) · [Scale elimination receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank1_correction-20261202.json).
