# Rank-four (2,2): actual graph-zero slices and the two non-pure join

Fix the c=0 returns with total and visible rank four, original graphs (2,2), and common middle rank two. Work with the six probe columns ordered as two middle and four outer columns. Let H be the two-dimensional kernel of the common middle projection, and Q=H∩TN. The cap of three on either augmented graph leaves at most one graph-zero probe line per side.

## Deriving the slices

**TN present.** The middle-channel projection of a TN row is zero, and the joined two outer-channel TN map is injective. So any nonzero TN row supplies a nonzero pure outer probe on each side. This forces both slices to be lines, and the two responses of any TN row lie in the same raw outer line by the literal reversal of the partner channels. Their joined image is at most two-dimensional, so dim Q≤2. If dim Q=2, the whole H is TN; the two-channel right-kernel equation on the common outer line would then vanish on both copies of that line. Writing N0,N2 for the two four-row halves of a right kernel frame of the joined TN map, this would require hN0=hN2=0. The literal checker gives det[N0 N2]≠0. Hence dim Q=1. The actual two graph-zero lines are both (0,h). This case is [closed](p05_doublet_carrier_rank4_both_two_tn_graphdrop_lift_no-20261202.md), including singular graph stacks.

**TN free.** The physical outer projection H→E is an isomorphism. The joined middle-to-outer map J⁻¹ on the eight physical coordinates is invertible. As both images on E have rank at most one, they each have rank exactly one. Write the lines as hL,hR, both nonzero, and use the two canonical physical rows E=diag(hL,hR)J. Their middle-channel graph is zero. On side i the middle-channel outer output is h_i on its own row and zero on the opposite row. Since the actual slice is a line with nonzero outer projection, the opposite row has zero full probe, not a pure middle probe. If d_i is the middle-channel middle output on its own row, the actual slice is

    S_i = span((d_i,h_i)).

Neither purity (d_i=0) nor hL=hR follows. Both augmented ranks are exactly three. The [both-pure](p05_doublet_carrier_rank4_both_two_middle_two_pure_core_no-20261202.md) case is closed. The [one-pure two-full](six-rank-four-tn-free-one-pure-two-full-no-20261202.md) case is closed; a [deficient pure-side slot](six-rank-four-tn-free-zero-read-no-20261202.md) must have two nonzero proportional canonical reads. Neither-pure is distinct.

## An exact test on H when both lines are non-pure

Use the two canonical generators in each outer channel, in left channel order; reverse the right tensor's channel rows accordingly. Let G_i,M_i be each resulting 4×2 literal graph and middle-probe table on E. Write d_i=t_i z_i with z_i a normalized nonzero row and t_i≠0. For the probe to lie in the augmented readout, there must exist a graph normal component n_g such that

    G_i n_g + M_i n_m = 0,     n_m≠0,     z_i n_m=0.

Equivalently, M_i−G_i beta_i has all rows in span(z_i) for some 2×2 beta_i. Keep this normal incidence, not just the determinant of [G_i M_i], since the graph rank on E may drop. Select a two-entry column k_i with z_i k_i=1 in either projective patch. Set A_i=M_i k_i. Let C_i be the stack of invisible outer corrections from z_i, supported on its own canonical generator in both outer channels and reversed for the right side.

Write O for the common 4×4 corrected outer table on H before adding the invisible corrections. The literal corrected baseline vanishes on physical outer input and is exactly the same TN map on both sides after reversal. The full outer requirements on H are therefore

    O = G_i Gamma_i + s_i A_i h_i − t_i C_i,     s_i t_i = 1,  i=L,R.

Here the graph contribution from beta_i k_i was absorbed in the arbitrary Gamma_i. The reciprocal relation follows because the line generator is (t_i z_i,h_i): the coefficient of the z_i component of the middle read must multiply h_i/t_i. The joined pair of channel rows of O on each generator must be in the same six-dimensional TN row space, independently for the two generators. This ensures a common actual TN shift, rather than separate shifts for the two tensors.

Let L_i be a full left annihilator of G_i, retaining its actual rank. Remove Gamma_i by multiplying by L_i. Restrict O to the 12-dimensional space of the two TN shifts. The resulting homogeneous linear system has four scale variables (sL,tL,sR,tR) and twelve TN-shift variables. Project its kernel onto the four scale variables, or equivalently quotient its columns by the TN-shift columns first. Then **the exact H condition** is that its scale projection meets

    sL tL = sR tR ≠ 0.

Necessity follows from the reciprocal equations. Conversely, over the complex coefficient field rescale a preimage of such a vector by a single square root so both products equal one. The TN shifts then reconstruct O; each residual killed by L_i lies in im G_i, giving Gamma_i. Together with the normal condition this recovers exactly the six-probe containment on H. It leaves the extension to two transverse middle rows, the shared Hermitian metric, and both restricted cores untested. There is no graph inverse, fixed normal minor, or assumption of real coefficients in this H test.

[Literal checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_slice_join.py) · [Structure receipt](p05_doublet_carrier_rank4_both_two_slice_join-20261202.json).
