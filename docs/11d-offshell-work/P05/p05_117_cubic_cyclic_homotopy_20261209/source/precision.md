# Cubic regular reciprocity: diagonal and divided precision

Audit only; no physical read or previous control replay. Work on the established signed curve, with δ regular and s²=1−2δ, s=+1 at the marked fibre. Use the actual cochain/label identification of the same-section opposite reconstruction. Keep separate the literal compressed even maps M and the *constructed* upper-triangular charge enlargement.

## Exact inverse and opposite signs

In common δ coordinates put L=(q' M−M q)/δ and E(M)=[[M,L],[0,M]]. If the even fibre intertwines the two null charges then this follows by exact cancellation in the curve ring. The inverse edge must interchange the source and target q's:
$$
 L(M^{-1};q,q')=-M^{-1}L(M;q',q)M^{-1}.
$$
It is the upper block of E(M)^−1, not the same upper block with only the even diagonal inverted. This identity follows by multiplying the defining numerator on both sides by the inverse.

For moved endpoint pairings use the endpoint-specific bilinear graded adjoint; on odd maps (q_-=-q_+^\dagger) separately at each endpoint. If N=(M_+^†)^−1, the reciprocal reverse-dual L is
$$
 L_-(N)=-N L_+^\dagger N .
$$
Here † denotes adjoint between opposite endpoints, not ordinary Hermitian conjugation. Explicitly (L_+^\dagger=(M_+^\dagger q_+'{}^\dagger-q_+^\dagger M_+^\dagger)/δ), where transpose of an even–odd product incurs no Koszul sign. Multiplying by N on both sides and inserting q_- gives the minus. A scalar unit multiplying the within-endpoint Gram does not change its internal Ward adjoints, but it does change the dagger of a map between different endpoints. The verification assumes *exact* Ward endpoint representatives for this formula; an endpoint Ward equation known only to finite order can itself lose one order on division.

On the actual label curve put (B=P X/δ), where P is active projection and (U_±=(I±X)/s). The divided label map is
$$
 \ell_±=P(U_±-I)/δ={2P\over s(1+s)}\ ± {B\over s}.
$$
The inverse-label transition uses the opposite ± because U_±⁻¹=U_∓. In particular (ell_{U^{-1}}=-\ell_U U^{-1}), directly by ( (U-I)U^{-1}=I-U^{-1}); it is not simply −ell at the same label. The s=+1 coefficients through cubic are
$$
 (1+3δ/2+5δ²/2+35δ³/8)P
 \ ± (1+δ+3δ²/2+5δ³/2)B .
$$
For the same physical label use v_-=g⁻¹v, with archived inverse phases +i radical and −i active. Under (U_-=g^{-1}U_+g) the projected label and the divided projected label both transform by −i on this matched argument. In the off-diagonal B term the sign flip of the opposite block is canceled by the +i radical input; in the P term it is the −i active input. Replacing g by its central negative preserves matrix conjugation on U but fails this single-label relation. The charge read is linear in the transported label, then paired by the archived bilinear Ward convention. This all-order label identity fixes the representative with M=I; it is not an evaluation of the omitted M-dependent part of the cubic compression.

## Precision of the cubic Gram repair

Use the newly established cubic trace-free contribution (M_{\pm,3}=a_3 I+K/7) in each matched reconstructed sign, with (K^\sharp=K). Below cubic both maps have unit constant, coefficient 9, and coefficient 93/2. Choosing the strictly scalar beta endpoint Gram (1+18δ+174δ²+g_3δ³) gives the actual normalized cubic product mismatch
$$
 δ^3 D\bmod δ^4,\qquad D=(2a_3+837-g_3)I+2K/7 .
$$
The corresponding even difference (E=M_--N) has the same leading (δ^3 D), since the adjacent inversion and Gram unit have identity constant. Scalar selection of (g_3) cannot remove the K part. The scalar unit does not alter the beta internal charge adjoint.

For any regular lift D of that coefficient, subtract from the triangular difference the curved boundary of H(δ²D). This boundary has diagonal δ³D and upper block δ²(q'_-D−Dq_-), so it removes the *known* matched cubic diagonal and the associated leading quadratic divided mismatch. In particular even a scalar continuation that fits the scalar part does not remove that quadratic strict upper term coming from K whenever ([q_0,K]\ne0). Put (E-δ³D=δ^4Z). Exactly,
$$
 E(M_-)-E(N)-\{Q' H(δ^2D)+H(δ^2D)Q\}
 =\begin{pmatrix}δ^4Z&δ^3(q'_-Z-Zq_-)\\0&δ^4Z\end{pmatrix}.
$$
Thus the repaired representative agrees strictly through cubic on the diagonal and only through quadratic in the upper block. Full strict agreement of the divided cubic coefficient requires the additional residue test (q'_{-,0}Z_0=Z_0q_{-,0}) for all bound labels. An exact fourth-order diagonal repair supplies it; a proved scalar fourth error also suffices when the null charge frames coincide. In the actual q maps that equality at null follows because the null shear changes only the radical output. The required upstream projection is the **untraced common-active-frame quartic defect modulo the null active commutant** (or its directly signed Q-commutator), including the prescribed compensated multiplicity projection and the true endpoint pairings. Neither the normalized left trace nor the three compact sector traces determine it. The answer also depends on the regular lift used for D: adding δW to D changes the candidate cubic upper coefficient by the corresponding null commutator and changes the quartic diagonal simultaneously. If merely comparing up to regular homotopy, (H(E/δ)) is already valid without evaluating these coefficients.

For a concrete precision mutation, after the above known residual has been subtracted, take q=q'=[[0,1],[1,0]], N=I and a residual even edge I+δ⁴diag(1,0) on a graded two-state toy model. Both M have the same cubic even jet and regular unit. Their L difference is δ³[[0,−1],[1,0]], showing the missing cubic strict coefficient cannot be inferred formally. This counterexample concerns precision, not the exact signed selected field data. Pairwise reciprocity up to the regular triangular homotopy has the stated order; none of these conclusions certifies strict cubic L for the literal reconstructed edge without the additional commutator check or a stronger exact all-order equality.
