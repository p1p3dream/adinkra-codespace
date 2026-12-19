# Three independent spin-chart edges satisfy the cocycle modulo genuine gauge

**Result.** The three direct transitions satisfy \(F_{ab}F_{bc}=F_{ac}\) modulo actual \(d_JJ^2\) on arbitrary fields over a nonempty multidimensional triple open meeting \(t=0\). The direct \(ac\) edge is not defined by composition. This is one triple, not a global cover or an assertion about a kinetic action.

## Third frame and the common open

Use the original alpha and beta spin sections \(S_a,S_b\), with their fixed Weyl sign. Write \(N_q(w)=I+\Gamma(w)\Gamma(q)/2\) for the spin null shear fixing \(q\). Take the independent constant frame
\[
 G=N_k(2v_*)N_\ell(v_*/2),\quad
 k_c=Gk=4k+v_*+\ell/4,\quad
 \ell_c=G\ell=4k+2v_*+\ell .
\]
Here vectors denote Clifford conjugation, and \(v_*^2=-2\) as before. The third section is \(S_c(p)=G S_a(G^{-1}p)\), with its own boost root \(c\):
\[
 c^2=\alpha_c=p\cdot\ell_c=\alpha+4\beta+2\langle v,v_*\rangle .
\]
It transports the same \(k+t\ell\) to \(p\). Adjoin this root and invert it on the old spin cover \(a,b\ne0\). This is étale there; \(\delta=-t/2\) remains a nonzero divisor by flatness. At \(p=k+v_*+\ell\), \(t=0,\ \alpha_c=1,\ \beta_c=9/4\). The literal spin check with \(a=b=c=+1\) shows that all three sections differ and the three direct edge matrices have the stated signs. Their product identity holds on the entire common domain:
\[
 U_{ij}=S_i^{-1}S_j,\qquad U_{ab}U_{bc}=U_{ac}.
\]
Signs must be chosen for sections, not independently for edges. A section sign changes each incident edge by the central element and the product law still holds.

For the edge localizations below let \(w_{ij}=\eta_{ij}u_2(z_{ij})\det (M_{{\rm sh},ij})_s\). The exact triple open is the open of this spin base obtained by inverting \(w_{ab}w_{bc}w_{ac}\). Each factor is \(1\) at every common null point. In particular the displayed witness lies on this open, and the open is multidimensional. There is no inverse of \(t\) and no extra root beyond the three chart roots.

## Direct construction on every edge

For any of these exact spin stabilizers of \(K+tL\), commutation with the slash gives \(U=\begin{pmatrix}D&T\\uT&D\end{pmatrix}\) with \(u=t/2\). In the archived block form its inverse is
\[
 U^{-1}=\begin{pmatrix}D^\dagger&-T^\dagger\\-uT^\dagger&D^\dagger\end{pmatrix},
 \qquad H^\dagger=h^{-1}H^{\mathsf T}h .
\]
Conjugating \(L\) by \(U\) and by \(U^{-1}\), which are both literal vector actions, gives
\[
 DD^\dagger=D^\dagger D=\eta I,\quad TT^\dagger=\tau I,\quad
 \eta=1+u\tau,\quad Y=D^\dagger T=T^\dagger D\text{ transverse},\quad
 Y^2=\eta\tau I .
\]
For example the upper diagonal of \(U^{-1}LU\) is \(-T^\dagger D\), and the lower-left block of \(ULU^{-1}\) is \(DD^\dagger\). Invert \(\eta\) to identify the two norms and use these equalities. With \(z=1-\eta\) and \(\rho^2=\eta\),
\[
 U=\operatorname{diag}(C,C)(\rho I+X),\quad C=D/\rho,\quad
 X=\begin{pmatrix}0&Y/\rho\\uY/\rho&0\end{pmatrix},\quad X^2=-zI.
\]
The shear factor is Spin: \(X\) is the bivector of two perpendicular vectors \(\Gamma(Y/\rho)\) and \(K-tL\), with the factor \(1/2\). Reversal gives \((\rho+X)(\rho-X)=1\), and conjugation preserves the vector space by the Clifford anticommutator. The remaining factor fixes both \(K,L\) and is the transverse spin group, including its center. This proves the decomposition over a temporary norm-root extension. In the jet use the unique \(\rho=1-z/2-z^2/8\bmod t^3\) that is \(+1\) at null, and reconstruct exact relative compact matrices on the base by the previous central-sector descent. This uses
\(K_\epsilon=u_2(z)^\epsilon u_0^\epsilon \mathcal R_\epsilon(D/u_0)\), \(u_0^2=\eta\), invariant under \(u_0\mapsto-u_0\); no root is chosen on the base.

On each edge independently take \(\widehat T=u_2(z)Y\), \(u_2=1+z/2+3z^2/8\), in the nine linear raw stabilizers, set \(\phi=1+z/6+3z^2/40\), and use the exact shear matrix \(M_{\rm sh}=\sum_{k=0}^8(-\phi)^k n_{\widehat T}^k/k!\). Combine with that edge's exact compact lift. The same previous compact-plus-shear parameter congruence applies with these direct coefficients: reduce the shear exponential modulo \(t^3\), use the degree-107 divided difference, multiply by the compact jet, lift the parameter homotopy and divide exactly on each source. This gives a genuine exact chain map \(F_{ij}\) with ambient principal part \(P_{U_{ij}}\), and an inverse, on the edge open above. It retains the original \(ab\) formula since \(D^\dagger T=AvA/(2r^2)\) there, with \(v\) written as its upper Clifford block. Nothing in the definition of the \(ac\) edge uses \(F_{ab}\) or \(F_{bc}\).

## The weighted ideal and the restored Lie algebra

In the \(\delta^2\) jet consider differences of triangular chain maps that kill the ambient ideal (their principal term vanishes) and send each \(s_j\) to \(\delta^{m_j}J^2\). These form a two-sided ideal, also for the graded operators used in restoring the brackets. Left composition preserves \(J\) and the scalar factor. On the right use the exact relative chain equation
\[
 \delta^{m_i} M_s(i,j)=\pm\delta^{m_j} M_e(i,j).
\]
It preserves the source weight even when the intermediate parameter is shorter. Division is in actual \(J\): when both components are divisible, the divided pair satisfies \(\pi x=f(l)\) by canceling in the free Cartan cochains. Jet reduction of the pullback itself commutes with reduction of the coordinates since \(\pi\) is split surjective. Every sealed homotopy residual that factors through \(L\) belongs to this ideal, since its parameter primitive lands in \(J^1=0\).

The hatted generators represent the **raw** stabilizer Lie algebra in this quotient. For two rotations restore \(\widehat N=\widehat N'+\widehat A\) with its actual ordered active-radical product. The cross commutators vanish in the ideal quotient by the strict active comparison and the 144 sealed corrected mixed homotopies. In the quadratic reference the exact signed algebra is
\[
 [S_kR_\mu,S_lR_\nu]
 =-\tfrac12\{S_k,S_l\}[R_\mu,R_\nu]
  -\tfrac12[S_k,S_l]\{R_\mu,R_\nu\}.
\]
This uses strict active-radical anticommutation. The strict active and genuine radical brackets replace its anticommutators exactly in the quotient, yielding the same ordered correction as in the 36 sealed rotation identities. Restoring it cancels that correction, so the remaining reference is the geometric, normal-weighted compact commutator. Compact pairs act strictly. Compact conjugation of the nine restored generators follows from the compact-equivariant parameter homotopy panels and homogeneous continuation of their field homotopies by the source differential. The coefficient lifts are compact-equivariant, so the action includes the actual central sign, not just the transverse vector action.

For variance, the differential of \(P_{\exp X}\) at the identity is \(\mathcal L(X)=-\widehat N_X\). With this sign, \(\mathcal L\) is the Lie homomorphism modulo the ideal. In particular the ambient part of every bracket defect cancels, not just its effects on field solutions.

## Finite BCH and comparison with the three exact maps

In \(R/(\delta^2)\) the stabilizer elements whose compact reduction is the identity have \(U-I\) strictly upper block modulo \(\delta\). Products of two such differences lie in \(\delta\operatorname{Mat}\), and products of four vanish. Finite matrix log and exp apply. The log lies in the stabilizer Lie algebra: the finite polynomial \(U^s=\sum_k\binom{s}{k}(U-I)^k\) satisfies the Spin and centralizer equations for every nonnegative integer \(s\), hence identically by interpolation over \(\mathbb Q\), and differentiation gives the claim.

Its Lie algebra consists of the nine shears with arbitrary jet coefficients plus \(\delta\,\mathfrak{spin}(9)\). This follows also directly in the bivector basis: commutation with \(K+tL\) eliminates the boost and fixes the lower shear block to \(u\) times the upper block. The commutator of two shears is in \(\delta\) times compact; a compact-normal times shear bracket is in \(\delta\) times shear. The next possible bracket is again \(\delta\) times shear, and the fourth lower-central term is zero. Thus BCH has class at most three. On degrees two and three of the hatted complex any product of 39 near-identity generators vanishes modulo \(\delta\): the ambient radical-coordinate degree drops (bound 36), the relative count drops (bound 3), and a triangular word can cross between the two blocks only once. Hence products of 78 vanish in the jet. Exponentiating the Lie homomorphism in the ideal quotient is finite and multiplicative by the same BCH3 polynomial.

There is no ambiguity from the compact factor used by each edge. A compact element that reduces to identity is \(\exp(\delta Z)\), whose strict pullback action equals \(\exp(\mathcal L(\delta Z))\). Thus the compact and near-identity maps agree on their intersection. Their strict conjugation relation and BCH3 now give a group map on products \(C\exp X\) in the jet, independent of that splitting. In particular the compact factors of \(ab\cdot bc\) and of the *direct* \(ac\) edge have the same compact reduction, and their difference is an element of this intersection. The geometric matrix identity \(U_{ab}U_{bc}=U_{ac}\) implies equality of the induced jet maps modulo the weighted ideal.

Finally \(F_{ij}\) is in that same jet class **without** a false equality for the divided field primitives. Its ambient principal part and relative matrix agree with the compact-times-exponential jet through order two. The projected parameter primitive agrees modulo \(\delta^2\): a term \(N^i B_{\rm raw}n^j\) can survive there only with \(\lfloor i/36\rfloor+\lfloor j/3\rfloor\le1\), hence \(i+j+1\le74\), already included in the degree-107 divided difference. Degree one has the identity coefficient lift, and a difference of field primitives contributes on \(s_j\) with the factor \(\delta^{m_j}\). These statements put all three exact maps in the requisite jet classes, with right composition controlled by the weighted ideal rather than by claims about the divided columns.

For the **exact** even difference \(\Delta=F_{ab}F_{bc}-F_{ac}\), the ambient principal term cancels identically. The jet result and \(m_j\le2\) give \(\Delta(s_j)\in\delta^{m_j}J^2\) on the actual triple open. Consequently
\[
 K_s=0,\qquad K_e(e_j)=+\Delta(s_j)/\delta^{m_j}\in J^2,\qquad
 d_JK_e(e_j)=\Delta(e_j).
\]
The plus sign follows from the even chain rule. Exact division and cancellation use the free cochains, not a normal-order assertion about the arbitrary field. This supplies the genuine gauge cocycle for the one triple. No charge, curve, or pinned bracket replay is used.

[Exact receipt](p05_full32_cartan_triple_cocycle-20261203.json) |
[Checker](../../../scripts/offshell11/p05_full32_cartan_triple_cocycle.py).
