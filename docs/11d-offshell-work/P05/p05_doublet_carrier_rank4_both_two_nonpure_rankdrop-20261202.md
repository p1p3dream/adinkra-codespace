# Neither-pure (2,2): profile rank drops cannot occupy a three-dimensional normal component

Scope: fixed c=0, total and visible rank four, original graphs (2,2), common middle rank two, TN-free, and neither probe line pure. These are rank bounds for the projected normal incidence, not a test of whether a reciprocal scale or transverse lift exists.

Use the invertible A from the [whole-plane scale exclusion](p05_doublet_carrier_rank4_both_two_nonpure_cut-20261202.md). This time restrict only to the whole graph y=A x in P³×P³, with no extra hyperplane. The two profile determinants cut out a curve there. Write M_k for the two response matrices, G_i for the graph-only reads on E, and P_i for the graph-plus-middle reads on E. Keep the joined graph T=[G_L G_R] in common channel order.

For every pair of adjugate rows, reconstruct the two response rows and form the literal physical slot and profile tables. The checker uses all 16 pairs without dividing by an adjugate entry. If M_k has rank three, every nonzero adjugate row spans the correct response line; a rank condition on the physical readout is then equivalent to the corresponding minors vanishing on all pairs. A vanishing adjugate row merely gives a zero row in that trial table. The rank-at-most-two locus for each M_k is tested separately.

At 1009 with i=469, the following closed incidence restrictions on the entire projective diagonal are empty:

- Either response matrix has rank at most two, or either normal has zero middle part.
- Either graph-only read on E has rank at most one, or either graph-plus-middle read on E has rank at most two.
- The joined graph T has rank at most two.

The joined rank-at-most-three restriction instead has affine cone dimension one on this diagonal, giving a finite projective set in the reduction. Its points have graph ranks two and joined rank three. This finite set is not declared incompatible.

All equations are homogeneous, and the checks use affine cone dimension zero to certify emptiness in projective space, including all infinities. Emptiness on the special fibre lifts to characteristic zero for these projective closed restrictions. Every projective normal subvariety of dimension at least three meets the graph of A: in dimension three its effective codimension-three cycle has nonnegative multidegrees and pairs positively with the diagonal class. For higher dimension first take a three-dimensional ample section. Consequently the empty restrictions above have characteristic-zero normal images of dimension at most two. The diagonal finiteness test also leaves the joined rank-three normal locus of dimension at most three, not necessarily two.

Thus any three-dimensional component of the remaining compatible normal image can be pursued with both response ranks three and graph-only ranks two. None of the lower-dimensional rank strata is globally ruled out.

## The joined-rank-three compatibility test

If T has rank three and both graph tables have rank two, apply the left null row of T to Y_R−Y_L. Its four entries are exactly the graph-offset consistency conditions on the four scales. For each scale tuple passing them, choose one common outer table O_* before imposing the TN conditions. All common outer tables at these fixed scales are O_*+u v, where u spans im G_L ∩ im G_R and v is an arbitrary four-entry row.

For canonical H generator r, the extra correction u v changes the TN right-kernel values by

    v (u_(0,r) N0 + u_(2,r) N2),

where N0,N2 are the two four-row halves of the literal TN right kernel. The map from v to the four scalar TN conditions factors through the invertible [N0 N2] of the [slice certificate](p05_doublet_carrier_rank4_both_two_slice_join-20261202.md), followed by the two-by-two table of u entries tensored with I2, up to column order. It has rank twice the rank of that two-square. Thus at table rank two the TN equations can always be solved after graph-offset consistency. At table rank one there are exactly two additional linear compatibility conditions on O_*, independent of the particular solution chosen. The surviving scale kernel still has to meet the reciprocal quadric. This reduces the joined-rank-three case without counting it as a pass or an exclusion.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rankdrop.py) · [Dimension receipt](p05_doublet_carrier_rank4_both_two_nonpure_rankdrop-20261202.json).
