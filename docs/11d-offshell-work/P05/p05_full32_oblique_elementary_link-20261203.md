# An elementary radical link cannot preserve the two-charge ranks

**Result.** After extracting the active Clifford factor, an elementary charge-stable lattice link on the unramified null trait cannot preserve all two-radical product ranks. Over the reals, the rank changes by exactly one for **every** orthonormal pair. Over the complexes, the same rank change holds for a pair fixed and reversed by a compact involution that preserves the two lattices. The archived Spin(9) charge frame supplies such an involution. No assumption about a monomial, word degree, exterior basis, or position of the missing line is needed.

## Setting and rank reduction

Let \(R=k[[\delta]]\), \(k=\mathbb R\) or \(\mathbb C\), and let \(L\subset V\) be finite free \(R\)-lattices with \(\operatorname{length}_R(V/L)=1\). Both are stable under the reduced radical charges. Choose a real orthonormal pair \(v,w\) with
\[
 q_v^2=q_w^2=\delta,\qquad q_vq_w+q_wq_v=0.
\]
On the opposite trait with both squares \(-\delta\), the proof is unchanged after replacing \(\delta\) by \(-\delta\). A common unit in the equal-square form can likewise be absorbed into the uniformizer. Ranks below are ordinary ranks on \(V/\delta V\) and \(L/\delta L\), not ranks of the map \(L/\delta L\to V/\delta V\). In the archived active-factor model, the even product acts by the identity on the 256-dimensional active simple, so the reduced rank difference is multiplied by 256 before extraction.

Put \(u=q_v\), and regard the lattices as modules over \(A=R[u]/(u^2-\delta)=k[[u]]\). They are finite torsion-free \(A\)-modules: \(u\) acts injectively since \(u^2=\delta\). Hence both are free. The quotient is killed by \(u\), since \(q_v\) is nilpotent on the one-dimensional quotient. Choose an \(A\)-basis of \(V\) in which \(L=P V\), \(P=\operatorname{diag}(u,1,\ldots,1)\). Write \(\ell=(1,0,\ldots,0)\) on \(V/uV\), and \(W=\ker\ell\).

The second charge is semilinear for \(\sigma(u)=-u\): \(q_w=B(u)\sigma\). Its square gives
\[
 B(u)B(-u)=u^2 I,\qquad
 B_0^2=0,\quad [B_0,B_1]=0,\quad B_0B_2+B_2B_0-B_1^2=I.
\]
Thus \(J=[B_1]\) on \(\mathcal H=\ker B_0/\operatorname{im} B_0\) satisfies \(J^2=-I\). Stability of \(L\) gives
\[
 B_0=\begin{pmatrix}0&0\\ b&D\end{pmatrix},\qquad
 \left(P^{-1} B(u)\sigma(P)\right)_0
 =B'_0=\begin{pmatrix}0&c\\0&D\end{pmatrix},
 \qquad c=\ell B_1|_W.
\]
On either null fibre the product is \(u B(u)\sigma\) in the respective basis, using \(B'\) on \(L\). Modulo \(u^2\) its rank over \(k\) is \(\operatorname{rank}B_0\) or \(\operatorname{rank}B'_0\), respectively.

* If \(b\notin\operatorname{im}D\), then \(\ker B_0\subset W\), and \(\ell=\mu B_0\) for some row \(\mu\). Commutation gives \(c=\mu B_1 B_0|_W\), so \(c\) is in the row space of \(D\). The rank on \(L\) is one less than on \(V\).
* If \(b\in\operatorname{im}D\), then \(\ell\) descends to a nonzero covector \(\ell_{\mathcal H}\) on \(\mathcal H\). The rank on \(V\) is \(\operatorname{rank}D\). Equality holds exactly when \(c\) kills \(\ker D\). Since \(\ker D=W\cap\ker B_0\), this means \(\ell_{\mathcal H}J=\alpha\ell_{\mathcal H}\), with \(\alpha^2=-1\). If equality fails, the rank on \(L\) is one greater than on \(V\).

This rules out equality over \(\mathbb R\), even without Lorentz or compact covariance.

## The compact involution also rules it out over \(\mathbb C\)

Let \(h\) be an involution preserving both lattices and satisfying \(h q_v h^{-1}=q_v\), \(h q_w h^{-1}=-q_w\). It acts \(A\)-linearly by a matrix \(U(u)\). Its covariance equation \(U(u)B(u)=-B(u)U(-u)\) gives \(U_0 B_0=-B_0 U_0\) and
\[
 U_0 B_1+B_1 U_0=B_0 U_1-U_1 B_0 .
\]
It follows that \(U_0\) induces an invertible involution on \(\mathcal H\) anticommuting with \(J\). The line spanned by \(\ell_{\mathcal H}\), when nonzero, is stable under this involution, since \(h\) acts on the one-dimensional quotient. It cannot also be a \(J\)-eigenline: on such a line \(J\) would act by a nonzero scalar \(\alpha\), and anticommutation would give \(2\alpha\kappa=0\) for the nonzero involution eigenvalue \(\kappa\). So the same one-step rank difference holds.

In the archived real radical charge frame, the even transverse product \(h=\Gamma_2\Gamma_3\Gamma_4\Gamma_5\) is a compact Spin(9) element commuting with the radical selector \(T=J_{\mathrm{charge}}\Gamma_1\). On \(T=-1\) the checker verifies that \(h\) is an orthogonal involution with eigenspaces of dimensions \(8,8\), and gives a concrete orthogonal fixed/reversed pair. Therefore Spin(9)-compatible lattices satisfy the reversing condition even after complexification.

## Controls and scope

In a real two-generator exterior model, weighting the top gives ranks \(1\to0\), while using the enlarged vacuum for the ambient lattice and the regular lattice for the sublattice gives ranks \(0\to1\), both listed in the order \(V,L\). Over \(\mathbb C\), without the reversing covariance, equality really can hold for an isolated two-generator model: use
\[
 q_v=\begin{pmatrix}0&\delta\\1&0\end{pmatrix},\qquad
 q_w=\begin{pmatrix}0&i\delta\\-i&0\end{pmatrix},
 \qquad L=\delta R e_1+R e_2 .
\]
The product has rank zero on both null fibres. This is not a full 16-radical Spin(9) counterexample.

For the bilateral rank-index test this result supplies a two-radical word with nonzero rank difference for the elementary link, provided that the opposite comparison transports the same charge word (graded transpose, reversal or overall signs do not affect its rank). It does not exclude higher-colength links, unequal-square or ramified radical lattices, or a changed source/kinetic comparison. No shift, gauge, or large solver replay is used.

Replay the small exact controls and charge-frame check:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_oblique_elementary_link.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_oblique_elementary_link-20261203.json

Receipt SHA-256: f4294fab965fa6cc98ff590ba1de81ded0f29a17c678a7d3348a6fe0a51dd302.
