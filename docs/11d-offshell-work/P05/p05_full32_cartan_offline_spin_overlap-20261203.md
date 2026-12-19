# Two off-line spin sections and one finite null transition

**Result.** Two explicit spin sections transport the gravitational and Cartan polynomial complexes off the pinned line. On one nontrivial null overlap, the restored physical rotation gives a finite chain automorphism of the pullback, preserves genuine gauge, and changes both a vector field and a 36 gauge parameter. This is not regular finite descent on the whole overlap.

## Independent sections and variance

Use the actual slashes \(K=\Gamma(k)\), \(L=\Gamma(\ell)\), with \(K^2=L^2=0\) and \(\{K,L\}=2I\). In the archived basis \(K\) has upper-right block \(2I\), and \(L\) has lower-left block \(I\). Write
\[
p=\alpha k+v+\beta\ell,\qquad t=\alpha\beta+v^2/2=-2\delta_{\rm red}.
\]
For \(s_\alpha^2=\alpha\), the first section fixes \(\ell\) in its shear:
\[
S_\alpha=(I+\Gamma(v/\alpha)L/2)\operatorname{diag}(s_\alpha I,s_\alpha^{-1}I).
\]
For the independent second section, use \(v_*=e_{(2)}/2-e_{(7)}\), \(v_*^2=-2\), and the fixed choice \(W=(K-L)\Gamma(v_*)/2\). It interchanges \(K,L\) and \(W^2=-I\). For \(s_\beta^2=\beta\),
\[
S_\beta=(I+\Gamma(v/\beta)K/2)\operatorname{diag}(s_\beta^{-1}I,s_\beta I)W.
\]
Both conjugate \(K+tL\) to \(\Gamma(p)\). The first shear sends \(k\mapsto k+w-w^2\ell/2\), \(\ell\mapsto\ell\) for \(w=v/\alpha\); the second reverses the two null directions in that formula. These are symbolic on the respective algebraic spin covers after inverting \(\alpha\) or \(\beta\) and adjoining its invertible square root. There is no \(1/p^2\) and no choice of a global real spin branch. The sample uses both square roots \(+1\) and the indicated sign of \(W\).

For the archived invariant \(C\), use column conventions and
\[
P_S F(\lambda,\theta)=F(S^{-1}\lambda,S^{-1}\theta),\qquad
C\Gamma(p)=S^{-\mathsf T}C\Gamma(k+t\ell)S^{-1}.
\]
The dual coefficient action is inverse transpose. The derivative term \(\lambda\partial_\theta\) is invariant under simultaneous substitution. The slash term follows from the displayed identity in the transported differential, with the factor \(-2\) in the normal coordinate. Conjugation preserves the vector and bivector bilinear spans, hence both defining ideals, and gives \(\pi_p P_S=P_S\pi_t\). At the sample the checker verifies both inverses, \(S^{\mathsf T}CS=C\), the slash and all 66 vector/bivector reads for each section. In chart \(S\) the marked cochain map in field and parameter degree is \(f_S=P_S f_t\), so the pulled-back condition is \(\pi_p x_p=f_S(l)\). Gauge in that chart is \(dJ^2_S\), not all ambient exact changes.

## Restore the physical generator and integrate on the chosen fibre

At \(\alpha=\beta=1,\ v=v_*,\ t=0\), the transition from beta to alpha seed coordinates is
\[
U=S_\alpha^{-1}S_\beta=I+T_0,\qquad
T_0=T_{(1,2)}/4-T_{(1,7)}/2,\qquad T_0^2=0 .
\]
It fixes \(k\) but is not the identity. Restore \(N=N'+A\), where \(A\) is the removed ordered term \(\tfrac12T_{\mu i}h^{ik}S_k R_\mu\), using the same **hatted ordered composition** on the pullback. This uses the sealed individual maps and mixed and rotation comparisons modulo actual gauge. No old rank or bracket run is repeated. For \(N'f-fn'=\partial B'\) and \(Rf-fq=dH-Hd\), the strict active intertwiner gives
\[
 B_{\rm raw}=B'-\tfrac12T_{\mu i}h^{ik}S_kH_\mu,\qquad
 N_B f-f n_L=\partial B_{\rm raw}.
\]
Here \(n_L=n'_L+\tfrac12T_{\mu i}h^{ik}s_kq_\mu\), with \(s_k\) an active charge. The minus sign in \(B_{\rm raw}\) follows from \(dS_k=-S_kd\). The same formula on the sealed gravitational lifts gives \(\widehat N(x,l)=(N_Ax-\partial\widetilde B_{\rm raw}l,n_Ll)\). It is a chain map on \(J=\{(x,l):\pi x=f(l)\}\) and descends modulo \(dJ^2\).

At the sample \(P_U=e^{-N}\) by inverse-coordinate variance. The ambient generator is nilpotent in each polynomial degree because \(T_0^2=0\) on both spinor coordinates. The relative generator lowers radical count: the checker verifies this on every nonzero entry of the selected rotation and all radical charge arrays at null, and the left active action preserves count. Counts span 4 through 6 on fields and 1 through 3 on parameters, so \(n_L^3=0\). The triangular chain map therefore integrates by a finite polynomial. In particular,
\[
 B_{\rm fin}=-\int_0^1 e^{-(1-u)N_B}B_{\rm raw}e^{-u n_L}\,du
 =\sum_{i,j\ge0}\frac{(-1)^{i+j+1}}{(i+j+1)!}N_B^i B_{\rm raw}n_L^j .
\]
The integral specifies rational polynomial coefficients. Telescoping gives \(P_Uf-f e^{-n_L}=\partial B_{\rm fin}\). Use the corresponding sum with \(N_A,\widetilde B_{\rm raw}\) for \(\widetilde B_{\rm fin}\). The actual transition is
\[
(x,l)\longmapsto\left(P_U x-\partial\widetilde B_{\rm fin}l,\ e^{-n_L}l\right).
\]
Projecting the first coordinate gives \(f e^{-n_L}l\). The transition commutes with the total differential, is invertible by the opposite exponential and takes genuine gauge \(dJ^2\) onto itself, without field equations. This applies to the vector field and 36 parameter with first coordinates chosen by the literal cochain sections.

In active mask zero \(e_{v,0}\) reads back as \(e_{v,0}+e_{w_{01}}/4-e_{w_{05}}/2\), and \(s_{w_{01}}\) reads back as \(s_{w_{01}}+16s_{v,0}\). These are projections of the full raw results. The receipt retains the left active contributions, for 19 field terms and 14 parameter terms in total. The masks use the explicit left Clifford realization \(S_i=-g_i\) for \(i<8\) and \(S_i=g_i\) otherwise, for the archived right matrices \(g_i\). This flips the right metric sign on every opposite pair. The independent left factor acts by the graded tensor rule and the cochain map is extended left-Clifford-linearly.

An independent literal check on the corrected part reconstructs the sealed cochains and evaluates the finite transgression at the dense Cartan evaluation point with the two lambda scaling coordinates retained. For \(U(u)=I+uT_0\) the literal inverse pullback translates \(\lambda_{\rm rad,0}\) by \(u\lambda_{\rm act,24}\); the substitution must retain every radical lambda degree. For the 36 parameter the evaluated difference has 118 nonzero entries and is \(d_0\) of the recorded 368-entry primitive. For the vector field the corresponding supports are 1,556 and 7,743. These checks are finite evaluations at a pinned Cartan point with its scaling family, not an injectivity assumption on arbitrary cochains. The whole-cochain identity for the restored raw map is the finite Duhamel comparison above.

## Remaining descent identity

The absolute chain identification on each section is symbolic; the relative and gauge transition is finite on the single displayed null fibre, not just through a formal order. The missing identity on the regular overlap is
\[
P_{S_\alpha^{-1}S_\beta}f_t-f_tM_{\alpha\beta}
    =\partial B_{\alpha\beta}
\]
with a regular invertible chain map \(M_{\alpha\beta}\) on the same relative presentations and a regular cochain homotopy \(B_{\alpha\beta}\) lifting to the gravitational complex. The transition must also compose on further overlaps modulo actual gauge. The calculation does not prove these for generic stabilizer elements, normal deformations of the sample, or other choices of spin sheet. No global action or spectrum is asserted.

[Spin and readout receipt](p05_full32_cartan_offline_spin_overlap-20261203.json) |
[Literal cochain receipt](p05_full32_cartan_offline_overlap_actual_cochains-20261203.json) |
[Literal cochain checker](../../../scripts/offshell11/p05_full32_cartan_offline_overlap_actual_cochains.py) |
[Finite chain receipt](p05_full32_cartan_offline_finite_chain-20261203.json) |
[Spin checker](../../../scripts/offshell11/p05_full32_cartan_offline_spin_overlap.py) |
[Finite chain checker](../../../scripts/offshell11/p05_full32_cartan_offline_finite_chain.py).
