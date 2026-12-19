# The ambient mixed commutator passes on the scalar input

**Scope.** Both \(V\otimes U=16+128\) pair components pass on the scalar field and parameter with the saved first homotopies. The resulting pullback parameter is genuine for this scalar input. No claim is made on the other four input families or on rotation pairs.

Write \(N'f-f\ell=dG+Gd\) and \(Rf-fq=dH-Hd\) for the even and odd individual comparisons. Use
\[
 T=N'H+RG+Gq-H\ell ,\qquad O=fK+T.
\]
The free graded operator check verifies that the difference \([N',R]f-f[\ell,q]\) is \(dT-Td\). Since the ambient mixed bracket is zero and the saved relative residual is \(dK-Kd\), this gives \(dO=Od\). In particular, the signs of the two ordered terms \(RG\) and \(Gq\) are both positive.

For the scalar parameter, the checker binds the literal charge cleanup, the two Lorentz primitive coefficients from scalar to vector, the actual null Lorentz primitives on the scalar-family spinor, and the charge primitive on the vector parameter. The saved relative \(K\) has 80 entries on the scalar field and vanishes on its parameter. The order-zero parameter defect is literally zero; the corresponding primitive would have negative radical count, so there is no order-zero freedom to retain. The order-one defect has 2,304 entries and is closed. Its genuine ghost-zero primitive, recovered from the opposite active pair, has 4,096 entries. All 32 lambda coefficients agree exactly on the full vector/spinor tensor, and the checker verifies compact equivariance.

Use \(J(s)=\delta g\) and \(J(e)=(O(s)-dJ(s))/\delta^2\). The regular field primitive has 80,748 entries. The parameter identity is checked on the actual coefficients. The companion field identity follows by cancelling \(\delta^2\) in \(dO(s)=\delta^2O(e)\), using torsion-freeness of the cochain module. This addresses only the fixed first homotopies on the scalar pair.

For this source, lift the cochains by the existing coefficient sections. The first coordinate of the mixed correction is \(-\widetilde T+d_A\widetilde J+\widetilde Jd_L\). Its projection is \(fK\) by the verified identities, so together with \(K l\) it is a genuine pullback gauge parameter. Its differential gives the mixed residual on any pullback field supported in this relative input, without requiring \(d_Ax=0\). No global pullback Lorentz coherence is inferred.

[Receipt](p05_full32_cartan_ambient_mixed_scalar_input-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_ambient_mixed_scalar_input.py).
