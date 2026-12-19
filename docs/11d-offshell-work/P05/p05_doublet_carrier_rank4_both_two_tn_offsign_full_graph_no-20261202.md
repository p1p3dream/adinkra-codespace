# Off-sign TN-present (2,2) cannot have two invertible graph stacks

Scope: fixed c=0, full visible rank four, original graphs (2,2), common middle rank two, and a TN line. This excludes every off-sign response ratio with both graph stacks on the physical outer generator w invertible. It includes the interior ratios and does not bound the dimension of the enlarged allowed slot. The singular graph-stack atlas and TN-free non-pure branches remain separate.

## The middle-offset difference has rank one

The TN line supplies the same pure outer direction h on both sides. Write betaL and betaR for the middle offsets and gammaL and gammaR for the outer offsets modulo h; let Delta=betaL−mu betaR, with literal middle transport mu=−I. The corrected baseline outer maps and both invisible corrections exchange in partner order. On w the physical middle coordinate is zero, so the paired outer equations give

    [w_L0; w_L2] gammaL = [w_R2; w_R0] gammaR.

Both graph stacks are invertible. Therefore gammaL and gammaR have the same row space, of dimension at most two. The paired outer equations on arbitrary rows imply that both images of Delta under the two invisible correction maps, modulo h, lie in this common row space. If Delta had rank two, those two images before quotienting would together span the four-dimensional outer space, and after quotienting they would span dimension three. That is impossible. If Delta vanished, the [signed gate](p05_doublet_carrier_rank4_both_two_tn_present_signed_gate-20261202.md) would apply. Thus Delta has rank exactly one.

Let z span its row space. The two correction rows applied to z span D(z)=span((z,0),(0,z)). If h were not in D(z), its images modulo h would be independent. Both outer offsets would then have rank two. The [double-slot profile certificate](p05_doublet_carrier_rank4_both_two_tn_double_slot_glue-20261202.md) guarantees at least one small physical slot, and both slots of w are nonzero. Choose a linear transverse section with that small slot zero by subtracting w. On the nonzero line ker Delta, both paired outer corrections vanish. Since both gamma maps are injective and the small slot is zero, both left and right graph rows in the remaining slot must vanish. The entire physical outer part vanishes on that middle line. The middle channel would then give both gamma maps rank at most one, a contradiction. Hence h is a pair-copy row and its two component pairs lie in the same line z.

## A fixed degree-16 response field, then a projective ratio contradiction

Write w=(a h,b h)J with J the inverse joined outer map. Stack the first and last graph-plus-middle rows of both tensors, transporting the right graph coordinates by mu inverse. Subtract the left middle offset times the graph columns. The determinant must be zero because Delta has rank one. The exact determinant factors as (a²−b²)² C(h), where C is a fixed quartic independent of the response ratio. Off-sign, C(h)=0.

Parametrize h=(p u,p v,q u,q v), so z spans (u,v). Imposing C and the TN dual quadric yields no boundary points with p=0 or u=0. In the normalized patch p=u=1, the resultant in v is an irreducible degree-16 polynomial in q. A linear subresultant with unit leading coefficient fixes v in that field. The checker verifies both equations on the reconstructed h.

Because Delta has row space z, the two entries of Delta applied to (−v,1) must vanish. After clearing the two invertible graph determinants, both numerators have the exact factor a²−b², by the signed reversal identity. In the off-sign chart divide it out, leaving two homogeneous quadratics in the response ratio. At the good prime 101, i=10 and (q,v)=(79,19), their Sylvester determinant is 37. All normalization denominators are units. This nonzero resultant lifts to the irreducible degree-16 field and all its embeddings, excluding every projective ratio, including both axes. No transverse TN shift or metric was chosen.

The complementary singular graph-stack cases are listed in the [rank-drop atlas](p05_doublet_carrier_rank4_both_two_tn_graphdrop_atlas-20261202.md) and excluded by the [singular-stack lift certificate](p05_doublet_carrier_rank4_both_two_tn_graphdrop_lift_no-20261202.md).

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_tn_offsign_full_graph_no.py) · [Exact factor and resultant receipt](p05_doublet_carrier_rank4_both_two_tn_offsign_full_graph_no-20261202.json).
