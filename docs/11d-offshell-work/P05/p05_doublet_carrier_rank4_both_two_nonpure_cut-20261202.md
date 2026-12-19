# Neither-pure (2,2): common TN shifts fail generically on every normal component

Scope: fixed c=0, total and visible rank four, original graphs (2,2), common middle rank two, TN-free, and neither probe line pure. The [projected normal base](p05_doublet_carrier_rank4_both_two_nonpure_normals-20261202.md) is a four-dimensional complete intersection in P³×P³. This note rules out the generic point of every component at the H-level common TN-shift test. It does not exclude the residual locus.

## A projective cut that every component meets

Take y=A x for the invertible integral four-square A in the receipt, and x3=x0+2x1+3x2. This is a projective plane in the graph of a projective automorphism. Its cycle class is h_L times the diagonal class, where h_L and h_R are the hyperplane classes. For any four-dimensional component of the normal base, the class is a nonzero nonnegative combination of h_L², h_L h_R, h_R². The diagonal class is the sum of h_L^j h_R^(3−j) for j=0,1,2,3. Each of those three codimension-two classes therefore has intersection number one with the cut class. Every component meets the cut, regardless of whether its projection onto either normal factor is dominant.

On the cut, the two literal (2,2) profile determinants become quartics in P². At the split prime 1009, i=469, the common ideal in the chart x2=1 has square-free length 16, with basis of the form g(y), x−p(y); here x,y are the remaining affine coordinates on that plane. Both patches on x2=0 are empty. The degrees of the five residual factors are 1, 2, 2, 3, 8. Every point in each factor has both response matrices of rank three and both middle parts nonzero. Their adjugate rows give the unique responses and the checker records the normalization pivots.

## The paired scale matrix has rank four everywhere on the cut

On H form the two physical graph tables G_L,G_R in common channel order. Their join T=[G_L G_R] is invertible in all five residual fields. Write U for the first two rows of adj(T), and Q=G_L U. If Y_i=s_i A_i h_i−t_i C_i is the scale-dependent part from the [two-slice join](p05_doublet_carrier_rank4_both_two_slice_join-20261202.md), eliminate the offsets from O=G_L Gamma_L+Y_L=G_R Gamma_R+Y_R. This gives

    det(T) O = (det(T) I − Q) Y_L + Q Y_R.

For each canonical H row, the concatenation of its two channel outputs must annihilate the two-column right kernel of the literal TN join. This supplies four linear equations in the four scales. Their determinant is nonzero in each residual field. The linear homogeneous scale kernel is zero, so there is no need to impose the reciprocal quadratic on the cut.

Every characteristic-zero cut point specializes over the split prime, since the normal cut and the profile equations are projective. The whole special fibre was checked, including infinity. Nonzero residual pivots and determinants give valid characteristic-zero pivots at each point over them. Thus each characteristic-zero cut point has a neighborhood in the normal base where the rank-three response formula applies and rank four excludes the scale kernel. This implies that even the closure of the feasible normal image misses the cut. Since every four-dimensional component meets it, that closure has dimension at most three. Exceptional response and graph ranks and reciprocal-scale constraints remain on the residual locus; no transverse or metric test is implied.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_cut.py) · [Projective cut receipt](p05_doublet_carrier_rank4_both_two_nonpure_cut-20261202.json).
