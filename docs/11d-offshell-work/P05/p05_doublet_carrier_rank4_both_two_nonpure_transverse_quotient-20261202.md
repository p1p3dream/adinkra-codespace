# Neither-pure (2,2): pin the transverse row modulo H before testing TN

Scope: the regular TN-free, neither-pure H locus of the fixed c=0, total and visible rank-four returns. Assume an actual H lift with both scales nonzero on each side. This gives a complete rational transverse test modulo the two H translations. It neither classifies all residual normal components nor uses a metric.

Start with the [sign-free transverse system](p05_doublet_carrier_rank4_both_two_nonpure_transverse_descent-20261202.md). For a fixed physical middle input m, use rescaled physical outer coordinates u, the actual middle deviations d_i, and the common TN additions. On the two canonical H rows, the functionals d_i k_i have values t_i on their own row and zero on the other, with both t_i nonzero. Subtract suitable multiples of these two actual lifted rows to impose

    d_L k_L = d_R k_R = 0.

This does not change m. It preserves all full equations, including the common TN shift, and is a unique gauge in each affine transverse coset modulo H. It does not set the TN additions to zero.

The middle normal equation fixes the remaining deviation of each side:

    d_i n_m,i = −g_mid,i(m) n_g,i.

Together with d_i k_i=0 it determines d_i uniquely, since the two columns n_m,i and k_i are independent. The joined middle-to-outer read is invertible, so the middle outer equations now fix the entire rescaled physical outer row:

    u(m) = (g_mid,L(m) hat Gamma_L, g_mid,R(m) hat Gamma_R) J.

Thus the two H translations remove the apparent freedom in the outer row and middle deviations. They leave six common TN unknowns with fixed target rows.

## Three exact tests on the pinned row

1. Impose the four outer-channel graph-plus-middle normals on u(m).
2. In each outer channel form the required TN read from the rational target (g(u) hat Gamma_i + hat s_i (M(u) k_i) h_i)/p, subtracting the literal corrected physical-middle baseline and the deviation correction d_i D. The two four-entry reads must agree between the tensors after reversing the partner's channels. This is eight scalar comparisons.
3. The common joined target must annihilate the two-column right kernel of the literal TN join. If it does, rank six gives the unique common TN addition. If it does not, no choice of common shifts can repair it.

These conditions are necessary and sufficient on the stated normalized chart. Testing two independent m gives all transverse equations by linearity. The formulation is independent of the common normalization square-root sign, and the first two tests need no TN solve.

At the two existing exact H witnesses, the first test alone fails for both transverse middle generators. The four outer-normal residues at 13 are (4,3,9,0) and (9,10,5,0) for the first witness, and (10,7,12,2) and (8,11,1,11) for the second. This exposes the obstruction before matching or solving the TN rows, independently of the augmented-minor calculation. The chart denominators are units there. These are the same two witnesses, not additional exclusions counted by point. No zero-product or expanded-fibre case is covered.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_transverse_quotient.py) · [Pinned transverse receipt](p05_doublet_carrier_rank4_both_two_nonpure_transverse_quotient-20261202.json).
