# Neither-pure (2,2): a finite determinant divisor on the normal diagonal

Scope: fixed c=0, total and visible rank four, original graphs (2,2), common middle rank two, TN-free, neither probe line pure. On the diagonal y=A x from the [rank-drop preflight](p05_doublet_carrier_rank4_both_two_nonpure_rankdrop-20261202.md), the two profile quartics give a projective curve. This note constructs a finite necessary determinant scheme for the joined-rank-four part of that curve.

Take the first adjugate row of each response matrix as a polynomial representative h_i. Use the first entry of z_i=(-n_i,4,n_i,3) as the middle pivot. Keep the literal first middle column of the readout in A_i, so the scale variable sigma_i multiplies A_i h_i without division. With t_i multiplying the invisible correction C_i, the actual normalization would be sigma_i t_i z_i,1=1. Write Y_i=sigma_i A_i h_i−t_i C_i. For T=[G_L G_R], eliminate the graph offsets after multiplication by d=det T. The common outer table has numerator

    (d I − G_L adj(T)_top) Y_L + G_L adj(T)_top Y_R.

Apply the literal TN right-kernel frame separately to each of the two joined channel rows. This gives a four-square S. Its determinant has degree 62 and is a necessary equation without deleting coordinate boundaries:

- When both response rows and middle pivots are nonzero and T has rank four, any actual scale tuple is a nonzero kernel vector of S.
- If a chosen adjugate row vanishes, its amplitude column vanishes.
- If a middle pivot vanishes, the paired normal makes the corresponding middle column a linear combination of graph columns. The cleared projector kills that amplitude column. In either case the determinant vanishes automatically, so these artificial candidates are retained, not silently removed.

At 1009 and i=469 the two profile quartics and this determinant give affine cone dimension one. The hyperplane x3+x0+3x1+5x2=0 is disjoint projectively, and normalizing its linear form to one gives an affine scheme of length 992. The degree and co-dimension give the same length bound in characteristic zero. This length includes multiplicity and chart artifacts, not 992 lifts. The [subsequent reciprocal test](p05_doublet_carrier_rank4_both_two_nonpure_rank4_reciprocal-20261202.md) evaluates the full reduced support.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rank4_divisor.py) · [Determinant receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank4_divisor-20261202.json).
