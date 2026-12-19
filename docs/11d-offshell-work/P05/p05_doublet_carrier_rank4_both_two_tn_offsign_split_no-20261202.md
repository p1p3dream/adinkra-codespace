# Off-sign TN-present (2,2) cannot have two physical slot lines

Scope: fixed c=0, total and visible rank four, original graphs (2,2), common middle rank two, TN present, and off-sign response ratio on the outer generator w. Assume both two-channel graph stacks on w are invertible. This excludes the case where each slot of the **actual full physical outer projection** has rank one, even if its allowed slot kernel has larger dimension. It does not assume that h is not a pair-copy row.

The TN line forces both graph-zero slices to be the same pure outer line h. Write the physical outer generator w=w0+w2 with both slot parts nonzero. If both full physical slots are lines, choose representatives of the two transverse directions with physical outer part tau(m)w2, where m is the two-entry physical middle row. None of the TN lift is fixed here.

Let betaL,betaR be the middle probe offsets, with middle transport mu. Their difference in the left frame cannot vanish, since [glued offsets require a signed ratio](p05_doublet_carrier_rank4_both_two_tn_present_signed_gate-20261202.md). The two corrected paired outer equations modulo h give

    -tau(m) w_R2 gammaR = m (betaL - mu betaR) D0,
     tau(m) w_L2 gammaL = m (betaL - mu betaR) D2,

where gamma are the outer offsets modulo h, and D0,D2 are the literal invisible correction maps. If tau=0, both corrections lie in h, forcing the offsets to glue. Otherwise evaluation on ker tau gives betaL−mu betaR=tau ⊗ z for a nonzero two-entry row z.

The middle channel on the transverse rows determines the outer offsets: each has image at most one-dimensional, spanned modulo h by the corresponding response of w2. Pairing the outer equations on w and the transverse rows shows that their values on the left and right graph bases span the images of zD0 and zD2 modulo h. These two corrections are independent before quotienting and span D(z)=span((z,0),(0,z)). Therefore h lies in D(z), and both responses of w2 also lie in D(z). This conclusion does not set any TN shift to zero.

Parametrize z by a projective pair, h by its two projective amplitudes in D(z), and the response ratio on w by a third projective pair. Reconstruct w from the inverse joined outer map. The two last-slot responses lie in D(z) precisely when their four component pairs annihilate the perpendicular of z. These four equations and the TN dual quadric span the whole 48-dimensional space of grouped degree (3,3,2) after multiplication by monomials of complementary degree. The 60-row coefficient array has a nonzero 48-minor, determinant 465 modulo 1009. Thus there is no solution on any projective patch in characteristic zero.

An off-sign candidate with invertible graph stacks therefore needs a rank-two actual physical projection in at least one outer slot. The singular graph stacks and larger actual slot projections are separate.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_tn_offsign_split_no.py) · [Coefficient-span receipt](p05_doublet_carrier_rank4_both_two_tn_offsign_split_no-20261202.json).
