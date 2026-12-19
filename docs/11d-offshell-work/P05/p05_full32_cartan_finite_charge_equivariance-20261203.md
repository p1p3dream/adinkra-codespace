# Finite charge equivariance of the multidimensional overlap transition

**Result.** The exact two-chart transition \(\widehat F\) already constructed on the multidimensional open intertwines all 32 physical charges modulo genuine \(d_JJ^2\) on arbitrary fields. The same open, exact relative polynomial, and exact parameter-division construction are used. This is not strict intertwining on representatives, a triple-chart cocycle, or covariance of a kinetic action.

## Exact physical label and cancellation of the ambient coordinate

Use a column \(c=(c_r,c_a)\) for the physical charge label. In the unreduced Grassmann coordinates \(Q(c)=c^{\mathsf T}(\partial_\theta+B\theta)\), with
\[
 B=-\tfrac12 C_{\rm spin}\Gamma(k+t\ell)=\operatorname{diag}(\delta h,h).
\]
With inverse-coordinate pullback \(P_U\), the derivative coefficients transform by \(c\mapsto Uc\); the multiplication coefficients agree because \(B U^{-1}=U^{\mathsf T}B\). The checker binds the exact Laurent matrix \(U\) by the previous digest and checks \(U^{\mathsf T} B U=B\), including both spin signs. Therefore \(P_U Q(c)=Q(Uc)P_U\) exactly on the ambient cochain complex, not just modulo a normal power.

Write the fixed lifts as
\[
 \widehat Q(c)(x,l)=(Q(c)x-U_c l,q_c l),\qquad
 \widehat F(x,l)=(P_U x-Vl,Ml),
\]
where \(U_c=\partial\widetilde H_c\) and \(V=\partial\widetilde B\), with the corresponding odd and even signs. In
\(\Delta(c)=\widehat F\widehat Q(c)-\widehat Q(Uc)\widehat F\) the term containing \(x\) vanishes identically. Its two coordinates on \(l\) are
\[
 -P_U U_c - Vq_c+Q(Uc)V+U_{Uc}M,\qquad Mq_c-q_{Uc}M.
\]
This defines an odd graded map \(L\to J\): lift an arbitrary \(l\) to the pullback using surjectivity of \(\pi\), use the two genuine operators, and use the \(x\)-cancellation for independence of the lift. Also \(d_J\Delta+\Delta d_L=0\).

## Integrate the restored brackets in the parameter jet

For the regular shear generator \(\widehat X\) from the previous transition, use
\(\widehat N=\widehat N'+\sum a_{k\mu}\widehat S_k\widehat R_\mu\) with the actual ordered coefficient \(a=\tfrac12Th\) in the opposite-label convention. The sealed 144 mixed identities give \([\widehat N',\widehat R]\) as a genuine homotopy, and \([\widehat N',\widehat S]=0\) strictly. The ordered quadratic restores the geometric bracket:
\[
 [S_kR_\mu,S_j]=-\{S_k,S_j\}R_\mu,\qquad
 [S_kR_\mu,R_j]=S_k\{R_\mu,R_j\}.
\]
These equalities use the strict mixed 256, the strict active 136 and the radical 136 with their genuine homotopies. The checker verifies the resulting geometric coefficients on all 32 labels for each of the nine linear generators. The radical-pair correction in the new homotopy has a **minus** active product, since \(\partial(S_kK)=-S_k\partial K\) for an odd chain-closed \(S_k\). In total,
\[
 [\widehat N,\widehat Q(c)]=-\widehat Q(\widehat Xc)+\partial\mathcal H(c)
\]
with a genuine \(\mathcal H:L\to J\), not a relative-only correction. Its exact source chains are supplied by the sealed mixed and radical homotopies. Every constituent factors through \(L\).

For compact covariance use the same finite group action as in the multidimensional construction, including its center. The first parameter homotopies \(H_c(s)\) in the sealed five input families are in the genuine compact-equivariant panels: the vector trace and traceless cleanups, the scalar cleanup, the two spinor first homotopies and the \(16+128+432\) panels of the 36. The field homotopies are fixed by the signed parameter identity
\[
 \delta^m H_c(e)=dH_c(s)-(Q(c)f-fq_c)(s).
\]
Thus field covariance follows by regular cancellation, rather than a new field fit. The coefficient sections used to construct \(\widehat Q\) are the identity in degree one and the compact-equivariant Cartan Casimir section in degree two. Hence \(\widehat C\) strictly conjugates \(\widehat Q(c)\) to the charge with the compact-transformed column. This uses the full spin representation on the active factor and on the two center-odd multiplicities. A single spin-root reversal sends \(U,c_{\rm transported}\) to \(-U,-c_{\rm transported}\) and applies the actual central action to the compact factor, not its vector shadow.

Work temporarily modulo \(\delta^2\), sufficient for both source lengths. The ambient and relative nilpotence exponents modulo \(\delta\) are at most 36 and 3, respectively, so the triangular \(\widehat N\) has bound 39 and bound 78 modulo \(\delta^2\). Also \(\widehat X^4=0\bmod\delta^2\) on labels. Put \(E(u)=\exp(-u\phi\widehat N)\), \(c_u=\exp(u\phi\widehat X)c\). The exponentials are finite in this ring. The derivative of \(E(1-u)\widehat Q(c_u)E(u)\) is
\(\phi\partial(E(1-u)\mathcal H(c_u)E(u))\). Integration, only a rational polynomial coefficient identity, gives
\[
 E(1)\widehat Q(c)-\widehat Q(c_1)E(1)
 =-\phi\partial\int_0^1 E(1-u)\mathcal H(c_u)E(u)\,du .
\]
Postcompose with the compact action \(\widehat C\). The result is a genuine jet homotopy for the exponential transition \(F_{\exp}=\widehat C E(1)\) and its transported label, which agrees with \(Uc\) in this ring.

## Compare with the exact transition before dividing

The exact \(P_U\) and relative \(M\) agree with the exponential jet modulo \(\delta^3\), but the divided field columns of \(B\) need not. Only the following comparison on parameters is used.

The sealed compact-times-shear parameter primitive \(b\) agrees modulo \(\delta^2\) with the projection of the Duhamel primitive of \(F_{\exp}\). Indeed a shear term \(N^i B_{\rm raw}n^j\) can survive modulo \(\delta^2\) only if \(\lfloor i/36\rfloor+\lfloor j/3\rfloor\le1\), hence \(i+j+1\le74\). The previous degree-107 divided difference includes all such terms. Left multiplication by the compact jet gives the same congruence on the parameters. Since \(\pi:A^1\to B^1\) is the identity, their parameter **lifts** also agree modulo \(\delta^2\).

On a parameter \(s_j\) with signed basis \(d_Ls_j=\delta^{m_j}e_j\), the remaining difference \(F-F_{\exp}\) modulo \(\delta^2\) is a multiple of \(\delta^{m_j}\): a possible difference in the field primitive enters that parameter's correction only as \(\delta^{m_j}\widetilde B(e_j)\). In the composition \((F-F_{\exp})\widehat Q(c)(s_j)\), one must keep the target lengths \(m_i\), not assume that the individual field primitives agree. For the parameter coefficients the exact odd chain rule gives
\[
 \delta^{m_i}(q_c)_s(i,j)=-\delta^{m_j}(q_c)_e(i,j).
\]
Thus even a correction at the shorter target length has the required source factor. The checker confirms this transfer on the archived matrices, including the length-two to length-one entries. The other composition \(\widehat Q(Uc)(F-F_{\exp})(s_j)\) preserves the source factor directly. This proves that the exact \(\Delta(s_j)\) and the exponential defect agree modulo \(\delta^{m_j}\) in their two coordinates. No precision is borrowed from a divided field column.

## Regular division in the actual pullback

Here \(J^1=0\): both coefficient ideals start in lambda degree two and \(L^1=0\). In particular the genuine jet homotopy has zero parameter part. The jet defect on \(s_j\) is therefore divisible by \(\delta^{m_j}\), and the comparison above gives this for the exact \(\Delta(s_j)\) in \(A^2\oplus L^2\). This implies divisibility **in \(J^2\)**: after dividing both coordinates, the pullback relation holds by canceling \(\delta^{m_j}\) in the free Cartan cochains. Take \(K_s=0\) and define the exact regular parameter
\[
 K_e(e_j)=-\Delta(s_j)/\delta^{m_j}\ \in J^2,\qquad
 \delta^{m_j}d_J K_e(e_j)=-d_J\Delta(s_j)=\delta^{m_j}\Delta(e_j).
\]
The ambient and relative coefficient modules are torsion-free, so \(d_J K_e(e_j)=\Delta(e_j)\) exactly on the same open \(D((1-z)u_2\det M_{{\rm sh},s})\). This is a genuine gauge difference on every pullback field with no field equation. Both source lengths, all five families and both spin sheets are included. The triple-overlap comparison is separate.

[Exact receipt](p05_full32_cartan_finite_charge_equivariance-20261203.json) |
[Checker](../../../scripts/offshell11/p05_full32_cartan_finite_charge_equivariance.py).
