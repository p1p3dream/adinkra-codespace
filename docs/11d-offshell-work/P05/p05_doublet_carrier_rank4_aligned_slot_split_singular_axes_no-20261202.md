# P05: Singular non-reversal lift excludes the axes and leaves at most 12 projected pairs per graph root

Scope: fixed c=0, total and visible rank four, original graph ranks (1,1), augmented ranks (3,3), nonzero aligned middle, and outer projection rank two with response ranks (2,2). This is the singular aligned graph quartic and non-reversal slot-split E only. The [earlier finite atlas](p05_doublet_carrier_rank4_aligned_slot_split_singular_finite-20261202.md) uses the bidegree-(2,2) TN form Q and the bidegree-(6,6) augmented pure-middle lift minor D.

**No axis support.** If either slot is either coordinate axis, specialize its projective pair and retain the other slot as a full projective line. The homogeneous resultants of Q and D are 1000, 994, 994, and 1000 mod 1049 in the pinned quartic specialization. These are nonzero in the irreducible quartic field. In the two cases where D vanishes at the free slot's infinity, Q does not. Thus every surviving pair has both coordinates nonzero in each slot.

## Remove the reversal divisor before counting

Write the two slots as [a:b] and [c:d] and put delta = ac - bd. On the divisor delta=0, E is reversal-invariant and the probe two-planes on the two sides coincide. On a dense open part of this divisor that common probe plane has rank two: a pinned prime specialization has rank two, so this holds generically over the irreducible quartic field. The paired TN maps are exchanged. Thus the condition that both TN outputs lie in the common plane gives at most four linear equations in six TN variables. The coefficient matrix in the pure-middle lift has at least two independent homogeneous TN shifts. Even after adjoining its affine right-hand side its rank is at most 17. The chosen 18-minor D therefore vanishes identically on this irreducible divisor.

The quotient D1 = D/delta has bidegree (5,5) and is still a necessary zero in the non-reversal chart. Its homogeneous last-slot resultant with Q is a first-slot form of degree 20. At [a:b]=[1:1], where delta=1-t, the checker gives nonzero resultant 31 mod 1049 for the divided polynomial. No part of this division is used to fit a reversal case.

## Two invalid pairs consume at least eight units of degree

Let k be the kernel row of the middle-to-outer map and split it into k_A and k_D along the physical slots. The slot pair ([k_A],[k_D]) contains k in E and fails response rank two. Its reversal also fails response rank two. They are distinct, have different first-slot points, and lie off the reversal divisor: delta evaluated on the kernel slots is certified nonzero by residue 736.

At either invalid pair the constructed common probe vector h vanishes, so Q vanishes to order at least two in the two local slot variables. The rank-drop response rows occur in two separate outer-channel coefficient blocks of the lift minor. In each block a constant change of columns makes one of those columns zero at the invalid pair. Thus D, and D1 as well, vanish to order at least two there.

To see the contribution to the last-slot resultant, take first-slot local coordinate x and last-slot local coordinate y, with the pair at zero. The no-whole-fibre certificate implies Q is, after division by a local unit, monic in y and of the form y^2 + A(x)y + B(x), with A divisible by x and B divisible by x^2. The remainder of D1 in this quadratic quotient has the form d0(x) + d1(x)y with d0 divisible by x^2 and d1 by x. Its multiplication determinant is d0(d0 - A d1) + B d1^2, which is divisible by x^4. Thus each invalid pair consumes resultant order at least four at its distinct first-slot point.

At any other first-slot fibre, k distinct common last-slot points impose k independent evaluation conditions on the Sylvester map; its determinant vanishes to order at least k. The same local argument applies at projective infinity. This counts all valid projected pairs with an upper bound of **20 - 4 - 4 = 12 per graph root**. The bound is not an enumeration; it allows additional incompatible points and says nothing about the remaining metric and core equations.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_aligned_slot_split_singular_axes_no.py) · [Projective resultants and degree-budget receipt](p05_doublet_carrier_rank4_aligned_slot_split_singular_axes_no-20261202.json).
