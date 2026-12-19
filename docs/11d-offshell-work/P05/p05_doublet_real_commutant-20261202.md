# Allowing opposite signed weights to mix: the real commutant is quaternionic

2 December 2026. The [signed one-form obstruction](p05_doublet_projector_commutant-20261202.md) left open maps that mix the two opposite internal weights. On their ordinary **real** pair, the induced regular covariant charge commutant is quaternionic, not the algebra of real \(2\times2\) matrices. There is no nonzero proper real idempotent or real invariant wave image in this class. Over the complex numbers the paired commutant is \(\operatorname{Mat}_2(\mathbb C)\) and admits actual constant chain projectors, but each nontrivial one selects \(32|32\) complex waves and none defines a real splitting.

## Two constant chain maps

Let \(W_+\) and \(W_-\) denote the opposite signed wave fibres, of dimension \(32|32\) each over \(\mathbb C\). Here real means real coefficients in the literal differential symbol convention. Taking real fields does not identify a positive Fourier frequency with its own conjugate.

Use two internal rotations which fix all six momentum axes:
\[
 R:(z_1,z_3)\mapsto(z_3,-z_1),\qquad
 J:(z_1,z_3)\mapsto(i z_1,-i z_3).
\]
They fix \(z_2\), hence also the actual tilt axis. The rotation \(R\) exchanges signed weights, and \(J\) acts as \(+i\) and \(-i\) on the two respective signed spaces. Both are real rotations on the underlying vector coordinates. In the pinned Clifford basis their spin lifts are
\[
 R_{\rm spin}=\tfrac12(1+\Gamma_9\Gamma_5)(1+\Gamma_{10}\Gamma_6),\qquad
 J_{\rm spin}=\tfrac12(1+\Gamma_5\Gamma_6)(1-\Gamma_9\Gamma_{10}).
\]
The checker verifies orthogonality, the conjugation law on all 11 vector gammas, and that they fix all eight selected charge labels. Both also fix the transported charge labels since they commute with \(\Gamma_1\Gamma_7\). The metric, exterior form, spinor and vector-spinor maps are obtained by applying these rotations to each index.

For each rotation the literal gauge and reducibility coefficients commute on all six axes. The archive comparison checks 21 even Euler, six odd Euler, eight constant charge-arrow and 48 momentum-linear charge-arrow coefficients on the signed fields, reconstructing the full ambient equation rows. The conjugate half follows by reality. Both rotations preserve the raw one-form projection. On the signed pair,
\[
 R^2=J^2=-1,\qquad RJ=-JR.
\]
Thus the real quaternion generators come from actual local degree-zero chain maps, not just wave automorphisms.

## Complex multiplicity and the real restriction

By the signed calculation, each of \(W_+\) and \(W_-\) is simple for the joint algebra generated on waves by the eight effective charges and the old one-form projection. The second follows by conjugation or by \(R\). Identifying the two through \(R\) gives a two-copy complex multiplicity space. Its full commutant is \(\operatorname{Mat}_2(\mathbb C)\). These complex actions are all realized by complex linear combinations of \(1,J,R,JR\) at the level of induced wave actions.

Write a paired vector as \(x+Ry\) with \(x,y\in W_+\), and \(A=R\circ\mathrm{conjugation}\) on \(W_+\). Then \(A^2=-1\) and conjugation of the pair in these coordinates is
\[
  (x,y)\mapsto (Ay,-Ax).
\]
A multiplicity matrix respects this reality exactly when it has the form
\[
 \begin{pmatrix} a&b\\-\bar b&\bar a\end{pmatrix}.
\]
Its determinant is \(|a|^2+|b|^2\), so every nonzero operator in this real commutant is invertible. There are only the idempotents zero and identity. More generally, a complex invariant image would correspond to a multiplicity subspace of \(\mathbb C^2\). If that image descended to a proper nonzero real subspace, the multiplicity line would be stable under the antilinear map \((a,b)\mapsto(\bar b,-\bar a)\), whose square is \(-1\). No complex line admits such an antilinear map. Thus allowing a charge-invariant image with no condition on its complement does not open a real splitting.

As a positive control the complex constant operator \((1-iR)/2\) is idempotent on the signed pair, mixes the two weights, has raw ranks \(58|88\) and wave ranks \(32|32\), and respects the actual gauge, Euler and charge maps via the chain identities above. Its conjugate is its complement, not itself. It cannot produce a real half-sized block or a complex \(16|16\) block.

The same timelike-to-null regularity argument used for one signed weight supplies the one-form compatibility condition on the full paired quotient; no internal weight preservation is now assumed. The real obstruction therefore covers mixing the two weights within this pair, but not mixing other weights or changing the old resolution. No claim is made about invisible summands with zero physical image or the general eleven-dimensional off-shell problem. None of the potential-locality or little-group rank tests was repeated.

[Receipt](p05_doublet_real_commutant-20261202.json): 7c18fa6674a82556f4b1aa3997cb8d1a3b4950567cb6f371ae32457871bd5d13. Two runs were byte-identical.

    PYTHONDONTWRITEBYTECODE=1 python3 scripts/offshell11/p05_doublet_real_commutant.py
