# Independent transverse-axis average determines the orthogonal one

Use a left and right H-fixed matrix coefficient f(g), H the compact longitudinal SO(2) and transverse Spin(9). For a short evaluation bra against an H-fixed ket the *independent-axis averaged* read can use the H-averaged bra: the distribution is invariant under simultaneous transverse conjugation, and the literal bra and ket both have longitudinal weight zero. Do not use the bi-invariant formula on a raw point bra at a fixed pair of axes without that justification.

Let x,y be the two vector rotation cosines and let c be the dot product of the two transverse headings. The longitudinal 2 by 2 block U of their ordered product is triangular: the diagonal is x,y and the one off-diagonal entry has square (1-x²)(1-y²)c². Reversing the order transposes the role of the off-diagonal entries. In the prior notation p=1+det U, z=tr(U^t U)+2 det U-p². Thus p is unchanged and z=(1-c²)z_orth, where z_orth=-(1-x²)(1-y²). Because the matrix coefficient is a polynomial in precisely p,z, this is an identity at all angles.

For independent uniform transverse unit vectors in dimension nine the expectation of (1-c²)^j is (4)_j/(9/2)_j (rising factorials). The change of averaging is therefore diagonal on the p^i z^j basis with eigenvalues 1, 8/9, 80/99, 320/429. The band constraints are 4<=i+2j<=6. Independence means the **uncorrected** product of the two single-axis averages in the correct group order, without the conditional prefactor 99/80. The prescribed angular normalization factors do not depend on c.

The receipt conjugates this diagonal operator into the ten literal switch coefficients over the rationals. Every row is triangular in the recorded order, with nonzero diagonal, and every entry is checked on the full ten-monomial band. Setting c²=1 reproduces the separately reported all-attached contribution 46778 for N[3,2]. In the finite-comparison normalization, with existing lower physical values, the exact mod-65521 conversion is

    N_orth[3,2] = 49961 * (N_ind[3,2] - 8011) mod 65521.

This replaces the independent, partially attached and fully attached arms by one independent-axis contraction and arithmetic on sealed lower coefficients. The same triangular table applies to the remaining two switches when the preceding values are supplied. It does not compute any of those three independent overlaps, nor does one completed projected scalar settle the global source-image question.
