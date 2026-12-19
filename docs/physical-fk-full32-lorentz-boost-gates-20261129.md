# Two eleven-momentum obstructions for the fixed W65 line presentation

29 November 2026. The [Spin(10)-equivariant W65 timelike line](physical-fk-full32-spin10-w65-uniform-line-20261129.md) remains an exact polynomial line witness. The following are two separate necessary tests for extending it. Neither excludes a changed field/gauge architecture.

## 1. The even raw inventory has no finite Lorentz representation

Assume fixed finite parity-preserving Lorentz field spaces, restricting at \(p=e_0\) to the actual raw spaces of the line witness. The compact \(\operatorname{Spin}(10)\) characters of those spaces, including the actual old gauge tails, are
\[
 \chi_{\rm even}=\chi_{\Lambda^{\rm even}16_+}\,(\chi_1+\chi_{10}+\chi_{54})
                      +\chi_1+\chi_{10}+\chi_{45},\qquad
 \chi_{\rm odd}=\chi_{\Lambda^{\rm odd}16_+}\,(\chi_1+\chi_{10}+\chi_{54})
                      +\chi_{16_+}+\chi_{16_-}.
\]
The signs on the invariant multiplicity pairing do not alter the characters. The 56 even gauge tails are the time-time and time-spatial metric directions and the time-legged three-form; the 32 odd tails are the time-component vector-spinor. Thus the actual raw dimensions are \(2{,}129{,}976\mid2{,}129{,}952\).

The complexified Lorentz Lie algebra has type \(B_5\), with the same maximal-torus weight lattice as \(D_5\). Restricting a finite \(B_5\) field representation to the little group leaves its torus character, so the above character must be a **nonnegative integer** sum of \(B_5\) irreducible characters. The checker constructs the exact Fock weights, convolves the three multiplicity types and adds the old tails. Adjacent swaps and a sign flip verify full \(B_5\) Weyl invariance. Invariance is not sufficient for positivity.

The exact \(3{,}840\)-term Weyl-denominator extraction at every possible dominant weight yields 30 even terms and 16 odd terms. Using doubled orthonormal highest weights, the even negative terms are
\[
\begin{array}{c|c|r}
 2\lambda & \text{coefficient} & \dim V_\lambda\\ \hline
 (6,6,0,0,0)&-1&13{,}650\\
 (4,4,2,0,0)&-1&5{,}005\\
 (2,2,2,2,2)&-1&462
\end{array}
\]
All odd coefficients are nonnegative, which only passes this necessary complex-character test. The weighted dimension sums reconstruct both raw dimensions exactly. The search over dominant weights is exhaustive: the first coordinate of \(\rho-w\rho\) is nonnegative, so possible highest first coordinates are bounded by the largest first coordinate of the supplied character. The candidates are enumerated in the corresponding integer or half-integer lattice. Vector, spinor, and adjoint \(B_5\) characters provide independent small extraction controls.

The even raw space therefore is not the restriction of any actual finite Lorentz field representation. This obstruction applies to the **fixed raw inventory** regardless of momentum dependence of its operators. Adding a constant Lorentz-invariant pure gauge submodule alone does not repair this: quotienting out that fixed invariant submodule would still give an actual Lorentz representation with the impossible original character. A changed raw inventory with momentum-dependent auxiliary gauge, or a different timelike multiplicity, is a different problem. The three negative terms have total dimension 19,117; this is the dimension of a virtual defect, not a minimum gauge count or a constructed repair.

[Exact character checker](../scripts/fk/seal_component_full32_lorentz_character_gate.py) and [receipt](../results/component_euler_action_signature_20261129/full32-lorentz-character-gate-exact.json).

## 2. A constant raw fermion-to-boson return needs a large moving gauge image

This is a separate constraint directly from the polarized Clifford relations. Follow a smooth boost curve \(p(s)=e_0+s e_r+O(s^2)\), with \(s=0\) meaning the timelike base point, not zero momentum. Keep the real charge labels fixed in the authenticated chart. Suppose the two gauge images have constant rank near this point, and choose fixed complements as local quotient frames. Let \(B_a,F_a\) be the effective quotient maps at \(s=0\); let \(b_a,f_a\) be their derivatives. Normalize \(\kappa_{ab}(e_0)=\delta_{ab}\), where the anticommutator has coefficient \(2\kappa_{ab}\).

If the raw \(B_a^{\rm raw}\) is momentum independent, the only source for \(b_a\) in these frames is the changing even quotient projection. Write the even gauge as the graph of \(g_B\mapsto L_B(s)g_B\) over the gauge subspace \(G_B(0)\) with \(L_B(0)=0\). Then every \(b_a\) has image in the same space \(W=\operatorname{im}L'_B(0)\), with \(\dim W\le g_B=\dim G_B(0)\). A fixed complement in the odd raw module removes any derivative of the chosen input lift.

For \(a\ne b\), put \(T=B_aF_b\). At the base point \(B_aF_a=B_bF_b=I\), \(B_bF_a=-T\), and \(T^2=-I\) by the odd Clifford relation. The diagonal first jets eliminate the unknown \(f_a\):
\[
 f_a=F_a(\kappa'_{aa}I-b_aF_a).
\]
Inserting them into the even cross equation gives
\[
 2\kappa'_{ab}I-(\kappa'_{bb}-\kappa'_{aa})T
 = b_aF_b+b_bF_a+T b_aF_a-T b_bF_b. 
\]
The left side is invertible whenever \(\kappa'_{ab}\) or the diagonal difference is nonzero, since \(T^2=-I\). The right side has image in \(W+TW\). Thus the even quotient rank \(n\) must satisfy
\[
  n\le 2\dim W\le 2g_B.
\]
For every spatial axis the archived \(\kappa\) has a charge pair detecting the condition. For instance, along \(e_2\) use \((0,31)\), where \(\kappa'_{0,31}=-1\); along \(e_1\) use the diagonal difference \(-2\) on \((0,16)\). The checker verifies all 5,808 archived translation coefficients in the gamma chart and a small exact two-charge first-jet control where one moving gauge direction really supplies rank two. Reversing a cross sign in that control fails.

For the W65 line \(n=2{,}129{,}920\); with old-only even gauge rank 56, this right side can have rank at most 112. A constant raw \(B\) would require at least **1,064,960** moving even gauge directions at the base point. If \(B\) is allowed to vary, let \(r_a,r_b\) be the ranks of the projected raw \(B\) derivatives for the chosen charges. The same argument yields \(n\le2(g_B+r_a+r_b)\), hence \(r_a+r_b\ge1{,}064{,}904\) at the old-only gauge budget. This is not an obstruction to arbitrary momentum-dependent arrows.

For a raw-covariant polynomial continuation of the exact uniform line in its **fixed raw field and charge frame**, constant raw \(B\) is forced, not optional. Every positive-degree homogeneous part vanishes on \(t e_0\) by the line prescription. Covariance under fixed linear Lorentz actions then makes it vanish on the entire open timelike cone, hence identically. With unchanged timelike gauge rank, the bound above excludes such a continuation independently of the field-character test. Matching only up to momentum-dependent frames or allowing different line jets is not covered by this inference.

[Exact archive and sign checker](../scripts/fk/seal_component_full32_boost_rank_gate.py) and [receipt](../results/component_euler_action_signature_20261129/full32-boost-rank-gate-exact.json). The factorized rank inequality is the proof; the checker verifies its input and sign controls.

## 3. The literal auxiliary-even height shift fails the actual line gauge test

There is a useful formal change of height on the free quotient that illustrates why a new gauge presentation matters. Let \(P\) project to the old even subspace and \(A=I-P\). On the free quotient the localized conjugation by \(P+tA\) gives polynomial arrows
\[
 B'(t)=(P+tA)\widehat B,\qquad F'(t)=\widehat F(tP+A).
\]
Their squares are the correct free Clifford line identities and the old compressed arrows are unchanged. The formal-adjoint kinetic pullback gives \(K'_B=t^2K_{\rm old}\oplus(-G_{\rm aux})\) in the orthogonal split, and preserves \(K'_F=tG_F\). The sign on the raised even form is from the left factor at \(-t\), not ordinary same-momentum congruence.

This does **not** lift with the literal unchanged raw lower-tail prescription. For charge 0, take the unnormalized old physical odd vector
\[
\psi=(6I-{\rm FB6}_0 B_0)e_{63}
\]
on the transverse old fermions, with index 63 in the full old field chart. The checker verifies \(B_0\psi=0\) and that its raw \(B_0\) tail has coefficient \(-1\) in metric component \((0,2)\). In the full free quotient \(\beta=\widehat B_0 i_F\psi\) is purely auxiliary even and \(\widehat F_0\beta=i_F\psi\). With the unchanged raw tail arrows, the raised map \(F'_0(0)\) therefore sends \(\beta\) to \(i_F\psi\) with no odd gauge output. The next \(B'_0(0)\) has this nonzero old gauge tail, giving diagonal anticommutator coefficient \(-2\) there. The actual old line gauge is proportional to \(t\), so that nonzero constant tail cannot be removed by its saturation.

This excludes the literal raised lift with unchanged tails, not all new tail counterterms. The same checker verifies that this particular tail vector lies in the image of the old gauge-to-gauge \(B_0\), so this one cell does not itself obstruct adding a new degree-zero odd tail map. Even if those shared raw tail equations were repaired, the independent character obstruction in §1 would still apply to the same raw inventory.

## Consequence

Do not run an eleven-variable coefficient solve on the fixed W65 raw inventory. A successor has to change the raw representation or gauge presentation, and must also allow the needed \(B\) variation or provide enough even gauge motion. Passing these necessary tests would still leave the polynomial action and Clifford identities, actual gauge relations, and the absence of additional modes at nonzero null momentum. This does not alter the positive timelike-line witness, independent physical F/K, or the irreducibility question.
