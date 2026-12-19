# P05: Genuine common-core difference drops lie on one explicit line per pure-outer graph root

Scope: all lift freedom in the four full-visible rank-four pure-outer graph fibres. This is the unreversed common-kernel difference, not a shared inverse metric fit.

The [exact ambient factor](p05_doublet_carrier_rank4_pure_outer_core_anchors_no-20261202.md) supplies the common ambient kernel K of dimension nine and a Hermitian difference of rank two on K. Let U be its two-column factor, with an invertible two-square pairing, and let R be the seven-dimensional radical. Write ell for the hyperplane covector in the five ambient coordinates. The last two coordinates of ell cannot both vanish because the candidate projects onto all three physical directions. The two charts normalize one or the other of these TN coordinates.

Let S cut K by the three channel copies of ell, and let S_R be the same cut on R. The restricted common kernel is ker S. The rank of the two-column difference factor after the cut is

    2 + rank(S_R) - rank(S).

If this is two, the restricted Hermitian difference has rank two. If zero, the difference vanishes. If it is one, a potentially isotropic line remains and the difference rank is at most one.

On both TN charts, exact ideal computations over the graph coefficient fields give the following:

* The cut S always has rank at least two. The locus where it has rank two is two projective points in each graph fibre, given by an explicit square-free quadratic on the line below.
* The cut S_R has rank one on the line ell_0 = ell_1 = L(ell_2,ell_3,ell_4) = 0 and rank three everywhere else. It never has rank two. Its 2-minors generate that line's ideal, and its 3-minors generate the square of the same ideal.
* The expressions for L and the two-point quadratic glue exactly between the two charts. These are not conditions from a chosen pivot.

Hence **the common difference has rank two everywhere off that line**. On the line away from the two distinguished points it is identically zero, with common kernel dimension six. At the two points the common kernel has dimension seven and the cut factor rank is one, so the difference rank is at most one. The original rank-one core equations are still required on this line. The rank atlas does not claim the line or the exceptional common-metric loci off it are feasible.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_pure_outer_core_cut_atlas.py) · [Chart ideals and field coefficients](p05_doublet_carrier_rank4_pure_outer_core_cut_atlas-20261202.json).
