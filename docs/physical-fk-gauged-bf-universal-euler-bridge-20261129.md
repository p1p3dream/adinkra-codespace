# A universal-carrier BF bridge cancels the old Euler term, but fails mixed closure

29 November 2026. This changes the carrier in the [1/9-form BF test](physical-fk-gauged-bf-1-9-coupling-20261129.md) rather than repeating trivial scalar carriers.

## The declared fields and gauges

Let \(R=\mathbb R[p_0,\ldots,p_{10}]\), let \(C\) denote the real 32-dimensional charge spinor, and let \(S\) be the old spinor module. Use the real carrier \(W=\operatorname{Hom}_{\mathbb R}(C,S)\), dimension 1024, and its ordinary dual. Add two even auxiliary fields
\[
 A_1=R\otimes(V^*\otimes W),\qquad A_9=R\otimes(\Lambda^9 V^*\otimes W^\vee),
\]
with the independent actual wedge gauges \(p\wedge\) from degrees zero and eight, and the latter's wedge reducibility sequence down to scalars. No auxiliary odd fields are included in these maps. The old fields, gauge, kinetic operators and old-to-old supersymmetry blocks are unchanged, and the kinetic action is block diagonal between old and new.

Choose volume-dual coordinates on \(A_9\) so that \(D(p):A_9\to A_1^\vee\) is contraction by \(p\); set \(H(p)=\left(\begin{smallmatrix}0&D\\-D^{\mathsf T}&0\end{smallmatrix}\right)\). This gives the formally self-adjoint BF action with \(T^\dagger(p)=T(-p)^{\mathsf T}\). At every nonzero covector the quotient forms a perfect BF pairing over a complement to \(p\) and has zero Euler kernel modulo gauge, whether or not \(p\) is null. Both gauge and kinetic vanish at the origin; possible global zero modes are not classified.

## One shared all-charge polynomial witness on the old block

For each \(x\in C\), let \(P_x:A_1\to F\) be vectorwise evaluation at \(x\), where \(F=V^*\otimes S\) is the old gravitino. Let \(E(p)\) be the authenticated gravitino Euler symbol. Write the archived symmetric charge bilinear as \(J9(x,y):F^\vee\to F\), with
\[
 \{Q_x,Q_y\}_{F,\mathrm{old}}-t(x,y)I
 =\bigl(G_\psi H9(x,y)+J9(x,y)E\bigr)/54.
\]
Define the second constant return \(T_y:A_1^\vee\to F\) by its transpose:
\[
 (T_y^{\mathsf T}u)(x)=J9(x,y)u/216
 \quad\text{for }u\in F^\vee .
\]
This is well typed because \(A_1\) identifies with \(\operatorname{Hom}(C,F)\). Then \(P_xT_y^{\mathsf T}=J9(x,y)/216\). Define \(Z_x:F\to A_9\) from \(D(p)Z_x=-P_x^{\mathsf T}E(p)\) by the antisymmetric coefficient extraction in the [1/9-form test](physical-fk-gauged-bf-1-9-coupling-20261129.md), with all old spinor coordinates retained in the carrier. Indeed \(P_x(p\otimes w)=p\otimes w(x)\) so \(p^{\mathsf T}\) contracted against the vector slot of \(P_x^{\mathsf T}E(p)\) is zero. Extraction uses no inverse momentum.

With
\[
 L_x=(P_x,\ T_xD),\qquad M_x=\binom{-T_x^{\mathsf T}E}{Z_x},
\]
the action equation is \(H M_x=-L_x^\dagger E\). The one-form gauge goes to the actual old spinor gauge; the nine-form gauge is killed by \(D\). The first component of \(M_x\) kills the old gauge and the second sends it into the actual nine-form gauge, using \(D Z_x G_\psi=0\) and polynomial wedge saturation. These are independent gauges on the indicated fields, not an Euler quotient.

The same maps for all charges give
\[
 L_xM_y+L_yM_x
   =-\bigl(P_xT_y^{\mathsf T}+T_xP_y^{\mathsf T}
           +P_yT_x^{\mathsf T}+T_yP_x^{\mathsf T}\bigr) E
   =-J9(x,y)E/54 .
\]
Thus the actual old-fermion OO Euler part cancels polynomially for all 528 charge pairs. The remaining term is the same actual old gauge. Old-boson OO is untouched because there is no intermediate auxiliary fermion. The coordinate identities are exact. A separate Lorentz-generator replay was not performed: intrinsically, if the authenticated old arrows and gauges are taken with their covariant tensor identifications, uniqueness of the constant \(J9\) modulo actual gauge implies its covariance. The explicit factorized witness does not require a new covariance claim to check its indexed polynomial identities.

## The same maps fail cross-charge mixed and auxiliary closure

At \(p=0\), \(L_x\) on the one-form field is \(P_x\), and \(M_x\) into the nine-form field is \(Z_x\). All ordinary and BF gauge maps and translation vanish there. Taking charges \((0,16)\) in the archived basis gives two exact failures, with zero-based field indices:

| Block | Input | Output | Coefficient |
|---|---|---|---:|
| OA, even auxiliary to old boson | One-form carrier slot 16, evaluated vector-spinor index 0 | Old boson index 0 | \(-2\) |
| AA, even auxiliary to even auxiliary | One-form carrier slot 16, evaluated vector-spinor index 95 | Nine-form dual bivector \((0,1)\), carrier charge slot 0 and spinor index 0 | \(-1\) |

The first is the \(B_0P_{16}\) contribution and the second the \(Z_0P_{16}\) contribution. The opposite term in each sum vanishes on the chosen input carrier slot. Neither can be hidden in gauge. At nonzero momentum this sector also violates strict parity equality: it adds 20,480 even quotient fields and no odd ones, giving \(20{,}655\) even versus \(320\) odd. Its actual raw field counts are 11,264 one-form and 56,320 nine-form components. No dimensions are padded.

This result gives a shared nontrivial carrier that realizes the complete old Euler cancellation, and two literal tests that any structurally different successor keeping these arrows must cancel. It is not an off-shell formulation, an irreducibility result, or an independent frozen physical F/K result.

The [factorized exact checker](../scripts/fk/seal_component_bf_universal_euler_bridge.py) verifies 65,421,312 pre-Euler cells in the four return paths, all 1,362,944 coefficients of the universal \(Z\) contraction, and 743,424 old spinor-gauge coefficients. It also replays 4,088,832 old-block coefficients on pairs \((0,0),(0,16),(0,17)\). The archived translation is \(\kappa=t/2\), so the anticommutator in stored FB6 units subtracts \(12\kappa I\). The half-translation mutation fails 704 and 352 cells on the two nonzero-translation pairs; \((0,16)\) has identically zero translation and cannot detect this mutation. Each replay also detects the wrong Euler sign. The all-charge polynomial assertion follows from the exact factorization and the already authenticated all-charge old homotopy, not from extrapolating the three replays. [Receipt](../results/component_euler_action_signature_20261129/bf-universal-euler-bridge-exact.json).
