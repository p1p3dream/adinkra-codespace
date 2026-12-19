# Proof of the global superspin convention join

For an antisymmetric coefficient matrix `A`, the pinned source algebra gives

    [A_ij Q_i Q_j,Q_k]=-4(AB_source)_ik Q_i.

Take `A=Gamma_abc C`. The orbital part of total Lorentz transformations drops
out of `p_[a J_bc]` because `p_[a p_b partial_c]=0`. The spinor commutator of
`12 W` is

    p_a[L_b,L_c]+p_b[L_c,L_a]+p_c[L_a,L_b].

The exact gamma and charge identities reduce the difference between this
matrix and `(Gamma_abc C)(H(p)C)` to

    H(p)^T Gamma_abc.

Since `(1/48)(-4)=-1/12`, this is exactly the displayed supersymmetry
variation of `Delta=W+(1/48)S`. It lies in the row span of the slash
constraint and therefore vanishes on its kernel.

For the null-frame count, exterior multiplication by a nonzero one-form has
kernel `p wedge V`, dimension ten, inside `Lambda^2 V`. Its rank is therefore
`55-10=45`. The frozen unit minor proves the lower bound without relying on a
dimension slogan. The ten explicitly checked kernel vectors prove the upper
bound. In the little-group decomposition the rank-45 quotient is

    Lambda^2(screen_9) plus screen_9 = 36 plus 9.

The first summand is the transverse rotation family and the second is the
null-rotation family. On the slash kernel, the quadratic supercharge term is
the unique inner spin correction whose commutator cancels the spinor action.
Consequently the transverse equations are the corrected Spin9 generators,
while the remaining nine equations set the null rotations to zero.

This proof establishes the convention and component coverage. Equality of
the joint kernel with the already constructed physical socle is a separate
theorem join using the sealed generic-null and actual-source results.
