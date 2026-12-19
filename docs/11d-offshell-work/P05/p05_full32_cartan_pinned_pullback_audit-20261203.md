# All 32 brackets close modulo genuine gauge on the pinned pullback

**Result.** On the actual pullback \(J=A\times_B L\) over the pinned momentum trait, the 16 radical charges close modulo the image of the genuine \(J^2\) gauge parameters on **arbitrary fields**. No field equation is used. The active and mixed brackets hold strictly in the same pullback. This is a fixed-trait statement about the changed complex, not a Lorentz-covariant family, an action, a spectrum calculation, or a global off-shell formulation.

## The maps and the genuine parameter condition

Write
\[
 J^g=\{(x,l)\in A^g\oplus L^g:\ \pi x=f(l)\},\qquad
 d_J=(d_A,d_L).
\]
Here \(L\) is the two-pair presentation in ghosts two and three. The [spinor-input receipt](p05_full32_cartan_spinor_input_homotopies-20261203.md) and the vector-input identities give regular \(H_i\) with \(R_i f-fq_i=d_BH_i-H_i d_L\). The [scalar](p05_full32_cartan_scalar_pair_coherence-20261203.md) and [non-scalar](p05_full32_cartan_nonscalar_pair_coherence-20261203.md) receipts give \(G_{ij}\) for all symmetric radical pairs:
\[
 d_B G_{ij}-G_{ij}d_L=fK_{ij}+\pi T_{ij}.
\]
Lift \(H_i,G_{ij}\) coefficientwise to \(A\). Degree zero and degree one have the identity coefficient section; in degree two use the top-Cartan [Casimir section](p05_full32_cartan_changed_vector_complex-20261203.md). These sections are regular on the trait and act only on the lambda coefficients. Define
\[
 U_i=d_A\widetilde H_i-\widetilde H_i d_L,\quad
 \widehat Q_i(x,l)=(R_i x-U_i(l),q_i l).
\]
Then \(\pi U_i=R_i f-fq_i\), so \(\widehat Q_i\) preserves the pullback. Also \(d_AU_i+U_i d_L=0\); the pullback charges anticommute with \(d_J\) and preserve its gauge image.

For a symmetric pair use
\[
 T_{ij}=-R_i\widetilde H_j-R_j\widetilde H_i+
             \widetilde H_iq_j+\widetilde H_jq_i,\qquad
 \widehat K_{ij}(x,l)=
 \bigl((-T_{ij}+d_A\widetilde G_{ij}-\widetilde G_{ij}d_L)(l),K_{ij}l\bigr).
\]
The projection of the first coordinate is \(fK_{ij}l\), exactly the defining \(J\) condition for the second coordinate. On a field, this gives a genuine degree-two parameter, not just a formal parameter in the relative free presentation.

## Radical brackets on arbitrary fields

The exact relative matrices obey
\[
 \{q_i,q_j\}-2\delta h_{ij}=d_LK_{ij}+K_{ij}d_L.
\]
The first coordinate of the pullback residual is
\[
 -\bigl(R_iU_j+R_jU_i+U_iq_j+U_jq_i\bigr)l
 =-(d_AT_{ij}+T_{ij}d_L)l.
\]
The \(d_A\widetilde G-\widetilde Gd_L\) term has zero graded differential, so the full identity is
\[
 \{\widehat Q_i,\widehat Q_j\}-2\delta h_{ij}
   =d_J\widehat K_{ij}+\widehat K_{ij}d_J.
\]
For every field in \(J^3\), \(d_L l=0\) because \(L^4=0\). The second term is therefore zero, independently of \(d_Ax\). This is closure modulo the actual pullback gauge on arbitrary fields.

## Active and mixed brackets

The pinned Clifford bilinears split into the constant active block at \(k\) and the radical block proportional to \(\delta\) along the chosen opposite normal. Restore the active simple by the graded tensor product. The active charges act on that simple and the radical charges on the multiplicity. The map \(f\) and the even \(H_i,G_{ij}\) are active intertwiners in that product. Coefficientwise lifting commutes with the active action; the lifted odd \(U_i\) anticommutes with it, including the relative action on its domain. Thus the active charges act diagonally on \(J\), their mutual brackets are strict, and the mixed brackets vanish strictly. This covers 136 radical, 136 active, and 256 mixed pairs.

The [checker](../../../scripts/offshell11/p05_full32_cartan_pinned_pullback_audit.py) binds the sealed homotopy receipts, verifies every relative radical pair as an exact matrix polynomial, checks the formal lift signs, and checks the split Clifford conventions. The [receipt](p05_full32_cartan_pinned_pullback_audit-20261203.json) does not assert that the final pullback has only the ordinary wave or that an admissible kinetic pairing exists.
