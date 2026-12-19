# An odd BF companion cancels the compressed bridge's origin defects

29 November 2026. A real graded polynomial subblock witness for the [66-carrier Euler bridge](physical-fk-gauged-bf-minimal-clifford-carrier-20261129.md), not an off-shell completion.

## The new module is genuinely origin singular

Keep the old component fields \(B,F\), their old arrows \(B_a:F\to B\), \(F_a:B\to F\) and their authenticated action. Keep the even auxiliary fields \(A=A_1\oplus A_9\) of the compressed bridge, with its independent wedge gauges and separate kinetic action. Add one odd \(1/9\)-form BF pair \(D_{\rm fld}=D_1\oplus D_9\) carried by the old real spinor \(S\) and its dual. Thus \(D_1=V^*\otimes S\) is a **new** copy of the old vector-spinor space, and \(D_9\) is a new dual bivector tensored with \(S^\vee\). These fields carry independent wedge gauges, with the nine-form tower reducible through degree zero. There is no old/new kinetic mixing. With contraction maps \(D_B(p):A_9\to A_1^\vee\) and \(D_F(p):D_9\to D_1^\vee\), the two auxiliary forms are
\[
 H_B(p)=\begin{pmatrix}0&D_B\\-D_B^{\mathsf T}&0\end{pmatrix},
 \qquad
 H_F(p)=\begin{pmatrix}0&D_F\\ D_F^{\mathsf T}&0\end{pmatrix}.
\]
They are respectively self-adjoint and skew-adjoint for \(T^\dagger(p)=T(-p)^{\mathsf T}\). The plus sign in the odd lower block is essential.

Both kinetic and gauge symbols vanish at the origin. At every nonzero covector, take a complement to the covector line; the two odd form quotients have a perfect BF pairing on that complement, tensored with \(S\) and \(S^\vee\). The odd Euler kernel modulo gauge is zero even for nonzero null momentum. This is a statement about local field symbols, not global zero modes. The odd addition is 352 plus 1,760 raw components and 640 nonzero-momentum quotient directions. The total parities are \(1{,}495\mid960\), which already rules out full closure in this small field inventory. The purpose here is to test the shared block equations without padding.

## Shared maps and exact action identities

Write \(\widehat Z:D_1\to D_9\) for the constant extraction satisfying \(D_F(p)\widehat Z=-E(p)\), with the natural vector-space identification \(D_1\simeq F\). This extraction uses the antisymmetric coefficient rows of \(E(p)\), not division by momentum. Let \(P_a:A_1\to D_1\) be the compressed constant return, and \(P_a^\sharp:D_9\to A_9\) its carrier-dual map (identity on dual bivectors). Then \(D_B P_a^\sharp=P_a^{\mathsf T}D_F\) and \(Z_a=P_a^\sharp\widehat Z\). Keep the compressed \(L_a=(P_a,T_aD_B)\), \(M_a=(-T_a^{\mathsf T}E,Z_a)^{\mathsf T}\), so the exact all-charge old-fermion Euler cancellation is unchanged.

Use the following blocks in the full odd operator, ordered even fields \((B,A)\) and odd fields \((F,D_{\rm fld})\):
\[
 \mathcal B_a=\begin{pmatrix}B_a&R_a\\M_a&U_a\end{pmatrix},
 \qquad
 \mathcal F_a=\begin{pmatrix}F_a&L_a\\M^B_a&V_a\end{pmatrix}.
\]
Set
\[
 R_a=(-B_a,0), \qquad M^B_a=\binom{0}{\widehat Z F_a}.
\]
With the initial constant auxiliary maps, set
\[
 V_{a,0}=\begin{pmatrix}P_a&0\\ \widehat ZP_a/2&0\end{pmatrix},
 \qquad
 U_{a,0}=\begin{pmatrix}0&0\\-Z_a/2&-P_a^\sharp\end{pmatrix}.
\]
The full kinetic cross equations are
\[
 H_F M^B_a=R_a^\dagger K_B,\qquad H_B U_{a,0}=-V_{a,0}^\dagger H_F .
\]
The first follows from the old adjoint identity \(B_a^{\mathsf T}K_B=E F_a\) (also \(E^\dagger=-E\)), and the second follows using \(D_F\widehat Z=-E\) and \(D_B P_a^\sharp=P_a^{\mathsf T}D_F\). The original old/auxiliary action relation for \(L,M\) is preserved. All maps preserve the actual gauges: \(B_a,F_a\) have their authenticated old gauge descent; \(P_a,P_a^\sharp\) are vectorwise/carrier maps; \(D_B\) and \(D_F\) kill the exterior gauges. Also \(\widehat Z\) sends \(p\otimes S\) into the actual polynomial nine-form gauge, since its contraction on that gauge is \(-E(p)G_\psi(p)=0\) and the exterior complex is exact in that degree.

The convention \(D_F Z_E=+E\), \(Z_E=-\widehat Z\), with \(R=(B,0)\) and all four companion-cross blocks \(R,M^B,U,V\) negated, is the same witness. It is conjugation by \(-I\) on both new odd form fields, and preserves both their kinetic pairing and their actual gauge.

## Joint origin gate

At \(p=0\) the actual gauge images and all translations vanish. In the even product \(\mathcal B_a\mathcal F_b\), old-to-old and auxiliary-from-old pieces vanish since \(F_b(0)=M^B_b(0)=0\). The old-from-auxiliary term cancels as \(B_aP_b-B_aP_b=0\). The auxiliary product is not the previously excluded algebraic-auxiliary nilpotence test: it is \(M_a(0)L_b(0)+U_{a,0}V_{b,0}\), and the two half paths in \(U V\) cancel the entire old path \(Z_aP_b\). In the odd product \(\mathcal F_a\mathcal B_b\), the terms involving \(F_a\) and \(M^B_a\) vanish, and the remaining \(L_a(0)M_b(0)\), \(L_a(0)U_{b,0}\), \(V_{a,0}M_b(0)\) and \(V_{a,0}U_{b,0}\) all vanish because the output is in the nine-form sector and the next constant map kills that sector. These are **ordered** identities, so they hold for every symmetrized cross-charge pair with the same shared maps.

The [exact checker](../scripts/fk/seal_component_bf_graded_origin.py) checks 1,362,944 coefficients of the \(\widehat Z\) contraction, 743,424 old spinor Noether cells, 171,730,944 ordered even OA origin cells across all 32 by 32 charges, and 5,270,760 ordered even AA coefficients in the \((0,16)\) and reverse controls. Omitting one of the two half paths is detected. The global AA statement follows from the explicit factorization, not from extrapolating the cross control. It also finds a transverse first-jet failure of the constant-\(U,V\) version: coefficient \(-1/2\) for charges \((0,16)\), \(p=e_0\), nine-form dual bivector \((0,1)\), vector carrier axis 0, into old boson coordinate 153. [Receipt](../results/component_euler_action_signature_20261129/bf-graded-origin-exact.json).

## A first-jet refinement closes all even mixed terms, but still misses translation

Keep the same modules and \(R,M^B\). Refine the polynomial auxiliary maps to
\[
 V_a=\binom{I}{\widehat Z/2}L_a,\qquad
 U_a=\begin{pmatrix}
            T_a^{\mathsf T}E/2&-T_a^{\mathsf T}D_F\\
            -Z_a/2&-P_a^\sharp
          \end{pmatrix}.
\]
They have the same origin coefficients as above. The added \(D_B\) terms annihilate the nine-form gauge, the added \(E\) and \(D_F\) terms annihilate the respective source gauges, and \(H_B U_a=-V_a^\dagger H_F\) continues to hold. For all ordered charge pairs, the even old-from-auxiliary term is now \(B_aL_b+R_a V_b=0\) polynomially. The even auxiliary-from-old term is \(M_a F_b+U_aM^B_b=0\), since \(U_a(0,\widehat Z)^{\mathsf T}=-M_a\). The unchanged old-boson OO follows because \(R_aM^B_b=0\).

However,
\[
  M_a L_b+U_a V_b=0
\]
also holds identically for the even auxiliary product, using \(U_a(I,\widehat Z/2)^{\mathsf T}=-M_a\). It therefore cannot supply its required translation. At \(p=e_0\), \(a=b=0\), the new even one-form vector slot 1 survives gauge: the product coefficient on that slot is zero, but the authenticated translation coefficient is \(2\). The receipt checks this normalization and the cancellation of the previous \(-1/2\) OA cell by the added linear term.

Similarly, on the companion odd one-form the old-from-auxiliary anticommutator is \(-F_aB_b-F_bB_a+J9_{ab}E/108\). At \(p=e_0\), \(a=b=0\), its input/output index 33 lies in a transverse vector-spinor slot and has exact coefficient \(-1\), so it too is not an actual gauge term. This fixed refinement is not the full allowed coefficient class and does not prove impossibility for all higher-jet graded companions. It gives a concrete separation: the even mixed equations can be solved for this module, while actual auxiliary translation and odd mixed closure still fail.

There is also a module count obstruction to repairing this inventory solely with more canonical \(1/9\) BF pairs. Every such pair, in either parity, changes that parity's nonzero-momentum quotient by \(20\dim W\); the required old even-minus-odd correction is 145, which is not divisible by 20. With the tested base \(1{,}495\mid960\), a further sector must contribute a parity difference of \(-535\). This is a necessary arithmetic criterion for a genuinely different module, not a test of the remaining mixed equations.

No finite full-32 completion, irreducibility result or independent frozen F/K claim follows.

The [adapted graded split](physical-fk-gauged-bf-adapted-graded-split-20261129.md) now identifies an invariant copy with the original gravitino defect in this refined module, despite the successful old-coordinate compression. A full graded tensor attachment in the adapted chart supplies the even auxiliary translation without new mixed terms, but cannot remove that invariant old defect.
