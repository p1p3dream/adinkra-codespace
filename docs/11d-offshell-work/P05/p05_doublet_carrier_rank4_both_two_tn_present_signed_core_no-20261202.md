# TN-present (2,2): the signed pure-middle lifts fail the common core

Scope: fixed c=0; total and visible rank four; original graph ranks (2,2); common middle rank two; a TN line; two pure physical middle transverse directions; and invertible two-channel graph stacks on the physical outer generator w. The [preceding gate](p05_doublet_carrier_rank4_both_two_tn_present_signed_gate-20261202.md) forces this subcase on its specified open stratum. This result does not assume that the open stratum exhausts the TN-present chart.

The TN line forces both probe slices to be the same pure outer line h. On the pure physical middle directions the outer offsets vanish and the two middle offsets agree in the common frame. Hence w has paired responses (h,εh) for ε=±1. The invertible outer-channel graph stack on w fixes the middle offset beta. Its denominator is the determinant d of that stack.

## Exact signed lift atlas

Let A,B be the reduced TN outer maps and N the right-kernel frame of [A B]. The TN line requires the two rows (hN0,hN2) to span a line. This is exactly a line rather than zero, since a TN two-plane cannot supply only one probe direction.

For each of the three physical source rows (w and the two pure physical middle basis rows), concatenate the two corrected baseline outer reads. A lift exists exactly when its product with N belongs to the line spanned by hN0,hN2. Indeed the target of the lift is allowed to differ by an element of h⊕h, and [A B] has full row rank. The two transverse read rows use the actual middle offset beta. Clearing d on those rows and adjoining vd=1 gives the exact projective rank-one equations with all denominator exceptions outside this subcase.

In each sign the three leading-coordinate boundary patches give the unit ideal. On the finite patch the exact saturated algebra has length four. One irreducible quartic in the last response coordinate, divided by i to use the real parameter t, determines all remaining response coordinates. All four t roots are real in each sign. At every root the eight-square with rows [A B], (h,0), (0,h) has rank seven. The three required affine lifts exist and are unique modulo the same TN line. Adding that TN line therefore fixes a single visible four-plane at each point.

## Metric-free exclusion

On each fixed plane the two literal augmented mismatch kernels have dimension nine, with a seven-dimensional intersection in the **original channel order**. Restrict both cores to their intersection. The same metric term diag(X,2X,X) cancels in their difference. If both cores had rank at most one, the difference of their restrictions would have rank at most two.

The checker constructs the frames over each irreducible quartic field and applies the true adjoint. The real t is fixed by conjugation, while i changes sign. At the split prime 1433 with i mapped to 542, the old-Gram difference on the common kernel has rank four at every residue root, and a nonzero three-minor is recorded for each. These nonvanishing determinants lift to characteristic zero and exclude all eight planes without fitting a metric.

The remaining TN-present branches include singular graph stacks, extra allowed slot directions, and pair-copy probe lines not covered by the signed-gate hypotheses. The TN-free non-pure branches are unaffected.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_tn_present_signed_core_no.py) · [Exact quartics and rank certificates](p05_doublet_carrier_rank4_both_two_tn_present_signed_core_no-20261202.json).
