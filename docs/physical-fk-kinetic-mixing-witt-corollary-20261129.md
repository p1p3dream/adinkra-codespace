# Kinetic mixing and the projective charge-space obstruction

29 November 2026. Corollary to the [real projective charge-space obstruction](physical-fk-real-charge-witt-obstruction-20261129.md).

**Result.** Arbitrary polynomial old/auxiliary kinetic mixing does not evade the obstruction if the auxiliary Hessians are constant and invertible, the auxiliary fields are finite, real, and unconstrained, the ordinary old gauge acts only on the old fields, and algebraic elimination gives the authenticated old quadratic action in the original old coordinates. The old-to-old supercharge blocks need not be fixed, even before elimination. The test still requires exact linear closure of all 32 charges to the original translations modulo the ordinary gauge, preservation of the full action, and regular polynomial transformations at the momentum origin. No field equations are imposed on the closure quotient.

The [formal local extension](physical-fk-formal-kinetic-witt-corollary-20261129.md) also rules out momentum-dependent auxiliary Hessians when they are invertible at the origin and the authenticated leading effective old action is retained.

## 1. Eliminate the mixed kinetic term without changing the gauge quotient

Work over \(\mathbb R[p_0,\ldots,p_{10}]\) with \(T^\dagger(p)=T(-p)^{\mathsf T}\). In the even sector the upper-right block is \(C_B^\dagger\) and the lower-left block is \(C_B\). The shift is \(S_B=A^{-1}C_B\); since \(A^\dagger=A\), \(S_B^\dagger A=C_B^\dagger\), and the effective block is \(K_{oo}-C_B^\dagger A^{-1}C_B\).

In the odd sector the upper-right block is \(-C_F^\dagger\) and the lower-left block is \(C_F\). Since \(D^\dagger=-D\), the shift \(S_F=D^{-1}C_F\) has \(S_F^\dagger D=-C_F^\dagger\). The effective block is therefore \(E_{oo}+C_F^\dagger D^{-1}C_F\), **not** \(E_{oo}-C_F^\dagger D^{-1}C_F\). In combined old/new notation this is
\[
 \mathcal K=\begin{pmatrix} K_{oo}&K_{oa}\\K_{ao}&H\end{pmatrix},
 \qquad S=H^{-1}K_{ao},\qquad
 T=\begin{pmatrix}1&0\\S&1\end{pmatrix}.
\]
The respective self-adjoint and skew-adjoint conventions imply \(S^\dagger H=K_{oa}\). Thus
\[
 T^{-\dagger}\mathcal K T^{-1}
    =\operatorname{diag}(K_{oo}-K_{oa}H^{-1}K_{ao},\,H).
\]
Both \(T\) and \(T^{-1}\) are polynomial. Gauge invariance under the old generator \(G\), which acts as \((G,0)\), requires \(K_{ao}G=0\); hence \(T(G,0)=(G,0)\). Conjugating the supercharges by \(T\) preserves strict closure on the actual quotient and action invariance. The effective old blocks after the transformation are the authenticated \(K_B(p)\) of degree two and \(E(p)\) of degree one, by the elimination hypothesis. The conjugated old-to-old supercharge blocks may differ from the original component transformations.

For the full parity-preserving shift \(S=S_B\oplus S_F\) and a supercharge in old/new blocks \(\left(\begin{smallmatrix}O&L\\M&N\end{smallmatrix}\right)\), conjugation gives
\[
 O'=O-LS,\quad L'=L,\quad
 M'=M+SO-NS-SLS,\quad N'=N+SL.
\]
Because \(G\) is homogeneous of degree one and the old coordinate gauge images together span both full old field spaces, \(SG=0\) implies \(S_0=0\). Therefore all four constant blocks are unchanged. The linear changes, in order \(O,L,M,N\), are \(-L_0S_1,\ 0,\ S_1O_0-N_0S_1,\ S_1L_0\). After eliminating the auxiliaries the old-field transformation is \(O-LS\); no equality with \(O\) is presumed. Requiring agreement with the known on-shell transformations would add a restriction to the already excluded class.

## 2. Recover the needed old identities from the conjugated first jet

For any real charge \(x\), write \(B'(x,p)\) and \(F'(x,p)\) for the conjugated old fermion-to-boson and old boson-to-fermion maps, respectively. Old-block action invariance gives
\[
 K_B B'=-{F'}^\dagger E.
\]
Its degree-one coefficient implies \(F'_0{}^{\mathsf T} E(e_r)=0\) for each of the 11 coordinate axes. The authenticated \(E(e_r)\) is symmetric and its kernel consists exactly of vector-spinors supported in vector slot \(r\). The intersection of two distinct such kernels is zero, so \(F'_0=0\) on the full old field space, not just after gauge projection.

Now let \(p=s e_0\), with \(s\) a formal scalar, and let \(B'_0,F'_1\) be the constant and linear coefficients along this line. At \(s\ne0\) the old gauge images are the same coordinate subspaces as at \(e_0\). Project a gauge-preservation identity onto the fixed target quotient at \(e_0\), then compare polynomial coefficients in \(s\). Each coefficient sends the fixed source gauge subspace to zero after projection. Thus \(B'_0,F'_1\) descend to the actual old quotient at \(e_0\). This does not identify the zero-momentum gauge fiber with the \(e_0\) fiber or divide by momentum in a field map. The degree-two old-block adjoint equation on that quotient is
\[
 K_* B'_0=(F'_1)^{\mathsf T} E_*.
\]
The auxiliary Hessian remains constant, and in the new coordinates the old-boson-to-auxiliary-fermion block starts at degree two by action adjointness. Thus the degree-one old-boson-to-old-boson closure equation gives
\[
 B'_0 F'_1=\|x\|^2 I_{\bar B}.
\]
The auxiliary-to-old return composed with the old-to-auxiliary source contributes nothing at this degree. These two identities replace the archived old-arrow identities used in the original charge-space proof. Full charge closure still fixes the total even and odd ranks to be equal at \(p=e_0\).

## 3. The same obstruction follows

The auxiliary constant complex and first-jet mixed equations now use \(B'_0\) and \(F'_0=0\). As in the original proof, the odd auxiliary homology vanishes, and the signed class of the even auxiliary homology \(H_{\rm ev}\) is constant in \(KO^0(\mathbb{RP}^{31})\). The replacement equations in §2 identify \({\rm im}\,F'_1\) with a tautological-line twist of \(\bar B\) and make \(W=\ker B'_0\) its orthogonal complement in \(\bar F\). The same even auxiliary first jet makes the charge-linear constant return an anti-isometry \(\lambda\otimes H_{\rm ev}\to W\). The signature differences of \(K_*,E_*\) are still 173 and 256. Consequently \(s(H_{\rm ev})=173-256[\lambda]\), with a nonzero reduced part of order 128. This contradicts the constant auxiliary signed class.

This corollary uses the existing [Euler coordinate-kernel receipt](../results/component_euler_action_signature_20261129/exact-with-quotient-cell.json) and [timelike kinetic and translation receipt](../results/component_euler_action_signature_20261129/real-projective-witt-obstruction-exact.json). The replacement old-arrow identities follow symbolically from the hypotheses, not by treating the archived old arrows as those of an unknown completion.

Both receipts were replayed byte for byte. A separate [small exact symbolic control](../scripts/fk/check_component_kinetic_mixing_normal_form.py) with nonzero polynomial mixing checked the even and odd shears, gauge preservation, and the constant and linear transformation blocks. Replacing the fermionic Schur-complement sign gave a nonzero residual. This control tests the algebra, not closure of a physical candidate. The parity signs, gauge descent and degree argument were also independently reviewed.

A successor cannot escape merely by adding removable algebraic kinetic mixing or changing the old arrow representatives. The [constant-radical corollary](physical-fk-constant-radical-witt-corollary-20261129.md) also treats singular constant auxiliary Hessians when stationarity is solvable for every old configuration. A general auxiliary gauge quotient, constrained modules, momentum-dependent singular kinetics, a different effective physical kinetic action, or closure only up to field equations lies outside this argument. It makes no claim about irreducibility or independent frozen physical F/K.
