# P05: Nonzero aligned middle, outer projection rank three is excluded

For fixed `c=0`, total and visible rank four, original graph ranks (1,1), nonzero common middle, and augmented mismatch ranks (3,3), let W be the three-plane killed by the common middle covector. Its physical outer projection E cannot have rank three. The argument includes every complex projective plane parameter and requires neither the shared metric nor any core equation. Outer projection ranks one and two are not tested here.

## The two probe readouts must be inverse on the same two-plane

The [aligned atlas](p05_doublet_carrier_rank4_aligned_aug_two_no-20261202.md) confines an outer three-plane E to one of four roots of the aligned quartic. E must contain both distinct kernel lines kL and kR of the middle-to-outer probe maps. Work over the irreducible quartic field. Complete these lines to a frame with the first two standard coordinate rows. Their join has nonzero determinant (306 under the split-prime specialization below). Write a third row p = x e0 + y e1 modulo the two fixed lines, with [x:y] projective. The basis for E is (kL,kR,p).

On side i, the graph-zero probe slice has dimension two. The middle-channel outputs of E on the four outer probes span a two-plane: take the rows from the opposite kernel generator and p as the two-row matrix R_i. Thus projection of the probe-only slice to R_i is an isomorphism. The [pinned three-minors on span(kL,kR)](p05_doublet_carrier_rank3_nonzero_middle_outer_two_no-20261202.md) show that its projection onto the two middle probes is also an isomorphism: the full augmented mismatch already projects with rank three to the graph line plus the two middle columns. These minors are independent of the TN lift and invisible entries. Consequently the transfer from middle-probe coordinates to the two coordinates of R_i is an invertible two-square U_i; its inverse is V_i. A channel row with graph amplitude alpha, two middle probe entries m, and four outer entries o must obey

    o = alpha b_i + m U_i R_i

for one common graph return b_i on that side. For a middle channel of W the graph is zero. Its two middle entries are therefore row r of V_i on the two active basis rows of E, and both vanish on its own kernel generator.

## Affine relax, then enforce one inverse identity

The literal middle probe coefficient of the two invisible variables is i/2 times the identity. It fixes the invisible variables in terms of the known base readout and the prescribed middle-channel probe entries. Substitute this into the outer-channel rows. The resulting joint system has 48 equations in 42 variables: 18 TN coordinates for the same three lifted visible rows, and 12 per side for b_i, U_i and V_i. Treating U_i and V_i as independent gives a necessary affine system; a physical solution still requires (U_L V_L)[0,0] = 1. No coefficient fit or assumption of generic invertibility is used.

For each of two pinned 42-row subsets let d be the square coefficient determinant and n_j its Cramer numerator for variable j. Every solution, including at d=0, satisfies n_j=d w_j, by the adjugate identity. The inverse identity implies the homogeneous equation

    n_22 n_26 + n_23 n_28 - d^2 = 0.

The two row subsets give forms of degrees 8 and 18. To see the degree bound, scaling p by a factor scales each equation on that row and its six TN unknowns by the same factor, and scales the second basis row of R_i. U_i's second column and V_i's second row transform with opposite weights. Thus each Cramer product has exactly twice the weight of d.

Specialize the quartic coefficient ring at the split prime 1013, with i mapping to 45 and the quartic root to 627. All inverted rational denominators are units. Exact interpolation at 9 and 19 distinct values recovers the entire reduced forms. Their values at [0:1] are 899 and 686, and their affine resultant is 718 mod 1013. Since both leading degrees are preserved, the homogeneous resultant in the quartic field is nonzero. It stays nonzero under each of the four characteristic-zero embeddings. This proves absence of a common zero over the complex projective line, not just a modular or sampled exclusion. The argument also covers singular Cramer subsets.

Only the lower outer-projection strata remain in this nonzero aligned chart. The zero-middle chart and other original graph ranks are outside scope.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_aligned_outer_three_no.py) · [Receipt and Bézout coefficients](p05_doublet_carrier_rank4_aligned_outer_three_no-20261202.json).
