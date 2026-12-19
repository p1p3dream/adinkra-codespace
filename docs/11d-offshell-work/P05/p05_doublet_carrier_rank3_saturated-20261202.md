# P05: Rank-three saturated border, exact support obstructions

For the fixed \(c=0\) returns, take a genuine rank-three visible factor \(U=(A,B,C,D)^T\) with nonsingular Hermitian \(J\). No \(TN\) chart or swap parity is imposed. On either literal tensor square with rank-two graph mismatch, the following branches are excluded:

* \(A=D=0\), for every signature of \(J\).
* \(A=0\) or \(D=0\), if \(J\) has at least two negative directions.
* A common flavor span of dimension two and definite \(J\). For mixed \(J\) on such a span, the \(2\times2\) matrix \(LML^\dagger\) must be singular, where \(M=\operatorname{diag}(4J,2J,4J)\).
* A common flavor span of dimension at most one, for every signature.

These are obstructions for the stated support classes, not for all rank-three \(H_{33}\). All \(s\le1\) branches remain separate.

## Saturated core equations with one common metric

Let \(V=[K_0U,K_1U,K_2U]\) and \(L=[Q_0U,Q_1U,Q_2U]\), using the top factors and subtracted graph maps of the same literal \(16\times16\) square. The bordered Schur form has rank \(2s+\operatorname{rank}(C|_{\ker L})\), where \(C=M^{-1}-V^\dagger S_0^{-1}V\). For \(s=2\), the rank cap is equivalent to
\[
 N^\dagger\operatorname{diag}(X/4,X/2,X/4)N
 =
 N^\dagger V^\dagger S_0^{-1}VN,\qquad X=J^{-1},
\]
where \(N\) spans \(\ker L\) and has seven columns. For each nonzero two-column pivot \(I\) of \(L\), take the free rows of \(N\) to be \(\det(L_I)I_7\) and its pivot rows to be \(-\operatorname{adj}(L_I)L_{\bar I}\). This gives a polynomial chart without dividing by the minor. Each saturated side contributes 49 real linear equations for the **same** nine real entries of \(X\). The linear coefficient map is injective: a nonzero Hermitian difference with indices \((p,n)\) gives a tripled form whose maximal totally isotropic dimension is \(9-3\max(p,n)\le6\), whereas \(\ker L\) has dimension seven. Thus any one saturated side determines at most one \(X\) for a given \(U\). The other side must use that same \(X\); if it is not saturated it still has its own bordered rank condition.

The checker recovers both sets of graph maps from the sealed square transfer and verifies the signed partner transformation on the full visible coordinates. An unrestricted rational factor checks the wiring of the two 49-row systems, not the existence or nonexistence of a candidate.

## Exact support obstructions

On the left, for channel tuples \((x,y,z)\in(\mathbb C^3)^3\), define \(u=Ax+Cy\), \(v=Dz-By\), and let \(P\) project to the first two flavor coordinates. The literal upper output splits into \((Bx+Dy,-Ay+Cz)\) and \((u+v,iP(u-v))\). The graph mismatch has the exact form \(L(x,y,z)=M_0u+M_2v\) with fixed \(2\times4\) matrices, verified coefficient by coefficient. The right uses the sealed outer exchange and middle sign with \(A,D\) swapped, evaluated on the same \(U\).

If the slot images all lie in a common \(f\)-dimensional flavor space, stacking \(V\) and \(L\) factors through four vectors in that space, hence has rank at most \(4f\). Write \(\ell=\operatorname{nullity}(LML^\dagger)\) on a saturated side. The radical of \(M^{-1}|_{\ker L}\) has dimension \(\ell\), since the orthogonal complement of \(\ker L\) for \(M^{-1}\) is \(\operatorname{im}(ML^\dagger)\). Consequently its restricted rank is \(7-\ell\). If the core vanishes on \(\ker L\), the equal Gram from \(V|_{\ker L}\) has that rank, so \(\operatorname{rank}[V;L]\ge9-\ell\). This proves the flavor-span claims: \(\ell\le 2\), and \(\ell=0\) for definite \(J\).

If \(A=0\), the entire first outer channel lies in \(\ker L\) and reaches only the first four top rows. The same applies to the last channel and the next four top rows when \(D=0\). Each literal principal four-square of \(S_0^{-1}\) on these rows has inertia \((3,1)\). Equality to \(J^{-1}/4\) forces the corresponding slot matrix (\(B\) or \(C\)) to have rank three and rules out negative index greater than one. If both \(A=D=0\), the two channel images must also be orthogonal across the top cross block \(S^{-1}_{01}\). That block is invertible, with exact determinant \(204271768401140188521329/27497473846417480108851855360000\) on each side. Two rank-three images in these four-dimensional factors cannot be mutually orthogonal under an invertible pairing: a rank-three left image has right annihilator dimension one.

The first remaining question is whether a rank-three \(U\) outside these exclusions can satisfy the shared saturated equations, with the required rank restriction on its partner. No general solve, fit of full tensor blocks, or prior root replay was performed.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_saturated.py) · [Receipt](p05_doublet_carrier_rank3_saturated-20261202.json) · [Graph and minor matrices](p05_doublet_carrier_rank3_saturated_matrix-20261202.json).
