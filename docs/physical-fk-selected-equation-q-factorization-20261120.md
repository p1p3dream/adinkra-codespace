# A polynomial factorization of the saturated physical equation quotient

20 November 2026. The ordinary Bianchi and Euler rows of the actual selected \(11D\) equation operator already give an explicit polynomial left inverse after multiplication by \(q=p^2\). This makes the saturated equation quotient an explicit image of a bounded-degree regular operator. It does not require a timelike or null chart, momentum division, or a right-PBW splitting.

## Recovering \(q\) times the curvature

Let \(S=\mathbf Q(i)[p_0,\ldots,p_{10}]\). Use the literal PBW algebra over \(S\), and let \(E:P\to Q\) be the selected equation operator on free ambient curvature and equation modules, with ordinary Bianchi, ordinary Euler, unchanged matter descendant and polynomial metric selector. Write \(e=p\wedge\), \(\iota=\iota_{p^\sharp}\), \(P_\gamma=\Gamma^a p_a\), and let \(W,T\) be the pinned Clifford wedge and trace. Construct \(H:Q\to P\) from the following formulas, ignoring the additional descendant and selector rows. All formulas are right-linear, including after central base change.

**Four-form.** On Bianchi output \(d=eG_4\) and Euler output \(b=\iota G_4\), use
\[
H_4(d,b)=\iota d+e b.
\]
The ordinary exterior anticommutator shows \(H_4E_4=qI\).

**Rarita curvature.** Let \(d=eR_\psi\), \(X=TR_\psi\), and use the convention with actual Euler row \(b=(WT-2I)X\), including the documented invertible normalization of that row. Since \(T W\) on spinor scalars is \(11I\), \(Tb=9TX\). Thus
\[
U(b)=-\tfrac12 b+\tfrac1{18}WTb=X,\qquad
H_\psi(d,b)=P_\gamma\bigl(Td+eU(b)\bigr).
\]
The identities \(Te+eT=P_\gamma\) and \(P_\gamma^2=qI\) give \(H_\psi E_\psi=qI\), with no localization.

**Riemann curvature.** Use subscripts 1 and 2 for the exterior pairs. Recover \(\rho\), the Ricci tensor, from the ordinary Einstein row \(b\) by
\[
\rho=b-\tfrac19\eta\,\operatorname{tr}b .
\]
Write \(d_1=e_1\mathsf R\), \(d_2=e_2\mathsf R\). If one differential Bianchi output is stored, the other is its pair-interchanged version. For the cross-pair trace \(U\) contracting the first index in each exterior slot,
\[
U(d_2)=\iota_1\mathsf R-e_2\rho .
\]
Indeed the three terms of \(d_2\) give \(p^a\mathsf R_{ab,cd}-p_c\rho_{bd}+p_d\rho_{bc}\). The formula is then
\[
H_h(d_1,d_2,b)=\iota_1 d_1+e_1 U(d_2)+e_1 e_2\rho .
\]
It gives \(q\mathsf R\) by the exterior anticommutator. When \(P\) is represented in an algebraic Riemann basis, compose this output with its constant pair-symmetry and algebraic-Bianchi projection. The projected formula still gives \(q\mathsf R\) and maps all equation row inputs into the declared ambient module.

In the literal Weyl basis, each entry of \(H\) uses central momentum degree at most two. The [independent exact replay](../results/fk_eq40_20261031/physical-fk-selected-equation-q-factorization-20261120/exact.json) uses all 66 polarized momentum evaluations and **337,590** curvature basis columns across them. The Riemann identity is checked even on the entire ordered pair product. The replay uses integer-scaled arithmetic in the pinned Clifford basis; deleting the Maxwell Euler contribution or either trace inverse is detected.

## A concrete regular realization of the torsion-free quotient

The three blocks give \(HE=qI_P\), so
\[
J=qI_Q-EH,\qquad
JE=0,\quad HJ=0,\quad J^2=qJ .
\]
The map \(E\) is injective since \(P\) is central-free. Also
\[
\ker J=(\operatorname{im}E:_Q q).
\]
For the reverse implication, if \(qy=Ex\) then \(qHy=HEx=qx\), and freeness of \(P\) implies \(Hy=x\); therefore \(Jy=0\). Thus \(J\) induces the exact regular isomorphism
\[
\frac{\operatorname{coker}E}{(\operatorname{coker}E)[q]}\ \simeq\ \operatorname{im}J\subseteq Q .
\]
In particular the quotient on the left has no central torsion, so **all** central torsion of \(C=\operatorname{coker}E\) is \(C[q]\). This gives a direct polynomial explanation of the simple-support part of the [ambient torsion theorem](physical-fk-frozen-physical-cokernel-total-torsion-20261120.md). Identifying this torsion with the actual rank-256 shell module \(\mathcal T\) still uses the verified physical equation and source comparisons.

The quotient map \(\pi:Q\to\bar C=C/\mathcal T\) and the inclusion by \(J\) satisfy \(\pi J=q\pi\). Hence multiplication by \(q\) on \(\bar C\) factors through the original free module \(Q\); the same is true on \(C\). In particular \(q\) kills every positive Tor of these two modules over the central ring and over the right-PBW algebra, against arbitrary left coefficient modules in the respective categories. No rank extrapolation from a residue field is required.

Over the regular right-PBW algebra, \((q)\) is precisely the ideal of central scalars whose multiplication on \(\bar C\) factors through a projective. Indeed a scalar outside \((q)\) is invertible after localization at the generic null prime, where the [exact harmonic normal resolution](physical-fk-selected-normal-exact-Betti-20261120.md) proves \(\bar C\) has infinite projective dimension. A projective factorization of the identity there is impossible. The same exact ideal \((q)\) annihilates the right-PBW class of \(0\to\mathcal T\to C\to\bar C\to0\): \(q\mathcal T=0\), and annihilation by any scalar outside \((q)\) would split the sequence at the generic null prime. The analogous central splitting question at the vertex is different.

## What this gives for the frozen physical comparison

On any central coefficient module \(B\), \(\ker(E\otimes B)\) can be computed on its \(q\)-annihilated submodule \(B[q]\), with no change to the resulting equation kernel inside the ambient tensors. This follows directly from \(HE=qI\) and exactness of tensoring the free curvature module into \(B\). It does not identify that kernel with the base change of the global polynomial shell solution module on arbitrary vertex jets.

For the unchanged ordinary extraction \(F_{\rm ord}\), the exact identity \(HEF_{\rm ord}=qF_{\rm ord}\) gives a chart-free test for physical curvature outputs of any proposed surviving column. The regular kernel of \(E F_{\rm ord}\) is the ordinary curvature kernel. This does not lift the independent ordinary matter gauges into that kernel, create a nonzero off-shell \(F\), or complete the separate cubic diagnostic.
