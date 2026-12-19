# TN-present (2,2): no signed response survives

Scope: fixed c=0, total and visible rank four, original graphs (2,2), common middle rank two, and a TN line. This closes the whole subcase in which the two responses on the physical outer generator w have ratio ε=±1. It does not assert that every TN-present response is signed.

## Reduce signed exceptional lifts to six middle offsets

The TN line fills the pure outer probe slice h on both sides. The literal physical reversal R interchanges the middle-to-outer maps F,G; it reverses the slot order and exchanges left and right graph coordinates with a minus sign. A signed w therefore belongs to the ε-eigenspace of R. If its graph stacks drop rank, they both have rank one. The [rank-one signed obstruction](six-rank-three-signed-outer-middle-no-20261202.md) applies unchanged: its proof uses only the two graph lines on w, their pure outer probe slices, the signs of the two responses, and the actual TN row. It does not use the dimension of the remaining middle projection. Thus both graph stacks on w are invertible. The signed middle reads on w fix the two graph-to-middle offsets and give betaR=−betaL.

Let gammaL,gammaR be the graph-to-outer offsets modulo h. Compare the corrected outer reads in reversed partner order on w. The corrected baselines and invisible correction maps agree under that reversal. The two graph rows on the right are −ε times the reversed left rows, so gammaL=−ε gammaR. On any physical projected row v, the middle-channel read therefore satisfies G(v)=εF(v) modulo h, since its right middle coordinate is minus its left middle coordinate. The part of v in the opposite eigenspace of R has both responses in h. If that part is nonzero, it and w give a two-plane mapping into h⊕h. The glued pure middle profile is preserved by R and hence holds on this plane. This contradicts the [cubic span certificate](p05_doublet_carrier_rank4_both_two_middle_one_no-20261202.md) with the same TN quadratic. All physical outer directions therefore lie in the same signed eigenspace.

Write beta=betaL. The allowed first-slot space is the left kernel of the literal four-square S(beta) obtained by subtracting the two graph-to-middle offsets on that slot. The other slot of a signed row is fixed by reversal. If this kernel has dimension one, all physical outer rows lie along w. The transverse rows can then be made pure physical middle and the [regular signed core exclusion](p05_doublet_carrier_rank4_both_two_tn_present_signed_core_no-20261202.md) applies. If the first-slot kernel has dimension at least two, the exact three-minor ideal of S(beta) fixes three entries of beta polynomially in the fourth. The remaining eliminant has six simple roots, with factor degrees 1,1,2,2 over the Gaussian rationals. At every root S has rank exactly two. On each signed allowed outer two-plane, the TN condition is a binary quadratic with a nonzero leading coefficient on its affine chart, so the projective search has at most 24 sign/offset/TN choices.

## The transverse lift fails before the core

Fix one allowed outer two-plane. Use w and an independent row v as a basis and write the transverse outer part as tau(m)v after subtracting w, where m is the physical middle input and tau an arbitrary linear functional. Put eta=F(v). The middle-channel read fixes gammaL(m)=tau(m)eta modulo h. The formula retains every transverse outer direction; it does not assume tau vanishes.

Use a right annihilator lambda of [A B] and both h-offset rows. It comes from the perpendicular to hN0 in the right-kernel coordinates, with hN2 enforcing the TN quadratic. Let c and r be the corrected old outer reads of w and v paired with lambda. Let p0,p2 be eta paired with its two four-entry halves. The two corresponding graph-weighted columns from w and v are C=p0 g0+p2 g2 and D=p0 l0+p2 l2, where g are the two graph rows on w and l on v. Let m↦m·U be the corrected old outer read on a pure physical middle row paired with lambda. TN additions cancel in these equations. The w and transverse lift equations imply

    c = tau·C,
    U + tau (r − tau·D) = 0.

If U is nonzero, tau=sU, giving c=s(U·C) and 1+s r−s²(U·D)=0. Eliminating s yields the necessary equation

    (U·C)² + c r (U·C) − c²(U·D) = 0.

It remains necessary when U=0 as well. The checker reduces this polynomial by the monic TN quadratic and takes its quadratic norm. For every offset factor and both signs, that norm is a unit modulo the offset factor at 1009 with i=469. All pivot and quadratic leading coefficients are units at the same prime. The unit norms certify nonvanishing over characteristic zero for every offset embedding and either TN direction. Thus no signed extra-slot branch lifts, without assuming a metric or testing a finite grid.

The complementary off-sign case is now closed by the [invertible-stack exclusion](p05_doublet_carrier_rank4_both_two_tn_offsign_full_graph_no-20261202.md) and the [singular-stack lift exclusion](p05_doublet_carrier_rank4_both_two_tn_graphdrop_lift_no-20261202.md). The TN-free non-pure cases remain separate.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_tn_present_signed_exceptions_no.py) · [Exact offset factors and unit-norm certificates](p05_doublet_carrier_rank4_both_two_tn_present_signed_exceptions_no-20261202.json).
