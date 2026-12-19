# A specified extra-fermion source: the flat vector-linear BF pair

2 December 2026. A published off-shell source supplies actual new fermionic rows on the ordinary bosonic section, without inventing an auxiliary character or fitting a coefficient. The rows descend through the old gauges and add 16 independent directions. **This particular source and gluing fail:** the generated arrows still cannot embed in a graded Clifford carrier, and the unmodified BF parent would also remove ordinary waves.

## Source and ordinary section

Use the Abelian five-dimensional vector multiplet \((A_\mu,\varphi,\lambda^i,X^{ij})\) and the neutral linear multiplet \((L^{ij},N,\rho^i,C_3)\). The latter's conserved vector component is dual to \(dC_3\). Its independent gauge is \(\delta C_3=d\Lambda_2\), with the ordinary exterior reducibility. Both added spinors are gauge-free. The flat density is the standard vector-linear action, [Kuzenko and Linch, Eqs. (2.34) and (4.10)](https://arxiv.org/pdf/hep-th/0507176v5), or [Kuzenko, Novak and Tartaglino-Mazzucchelli, Eqs. (8.23), (8.28), (8.29b)](https://arxiv.org/pdf/1410.8682). In flat background its terms include \(A\wedge dC_3\), the algebraic scalar and triplet pairings, and a nondegenerate derivative-free \(\lambda,\rho\) pairing. It is an independently specified source with both a new gauge complex and an algebraic fermion Hessian, not simply a duplicate of the old vector-spinor.

Use one copy for each of the two fixed old metric vector channels \(u=z_1,\bar z_3\). On the ordinary bosonic section identify
\[
 A_\mu^+=h_{\mu5},\qquad A_\mu^-=h_{\mu9},\qquad
 \varphi=X=L=N=C_3=0 .
\]
The superscripts denote the two channels within signed \(+1\); the opposite signed sector supplies their conjugates for the real action. The two metric projections are the unit coordinates of the [old local gauge map](p05_doublet_partner_gauge_chain-20261202.md); other vector flavors or old scalars are not substituted. Set the new spinors to zero on this section, then apply the independent source charge laws to compute the new rows.

For each fixed old charge label, start with the vector Wess-Zumino term \(V_2=-i(\vartheta\Gamma^\mu\vartheta)A_\mu\), restore its Wess-Zumino compensation, and read the gaugino variation from the coefficient of \(4\vartheta^2\vartheta^\alpha u_i^-\). This gives precisely the source field-strength variation with the scalar and triplet terms zero. The linear multiplet spinor variation is zero on the section because \(L,N,dC_3\) all vanish there. Thus the eight new rows are \((a_i,0)\), with \(a_i\) computed using the [locked charge frame](p05_omega_native_charge_anchor-20261202.md), without using the archived arrow coefficients in the native calculation. This is a 5D source: its native maps do not differentiate in axis 7.

## Exact gauge descent and generated-space test

For either old vector channel, the literal metric gauge gives \(\delta A_\mu=p_\mu\xi^u\) on all six momentum axes. The \(p_7\) shift of the metric's seventh slot does not change \(A_\mu\). The checker verifies this field-to-parameter map and all \(8\times21=168\) coefficients of the new-spinor gauge equation \(a_i K_{\rm B,gauge}=0\). The independent exterior gauge and reducibility for \(C_3\) pass the two zero compositions. No gauge is assigned to either new spinor to hide a residue.

At \(p=e^0\), use the actual \(44|80\) old pre-Euler quotient. The old concatenated arrow rank is 80. The 16 gaugino rows have rank 16 jointly and raising the old stack by these rows gives rank **96**. Hence they are not a common row redefinition of the old arrows. The linear multiplet's \(\rho\) rows, though present in the source action, contribute no generated directions on this section.

Now apply only the necessary shared-simple embedding test, not a coefficient fit. With \(H\) the concatenated augmented arrow and \(N\) spanning its relations, a map to a graded simple Clifford module requires \([c_1X|\cdots|c_8X]N=0\). At each of the two split primes 1009 and 1013, an invertible 96-column minor of \(H\) gives a relation basis regular at that prime. The ranks of these constraints bound the two characteristic-zero simple Hom dimensions by **6 and 0**. The total injective carrier rank on the generated fermions can therefore be at most \(8\cdot6=48<96\). Even retaining all ungenerated \(\rho\) coordinates cannot repair this restriction on the generated subspace. This result does not bound the number of auxiliary fields required by a different source or by a changed ordinary section.

## Independent failure of the direct BF pullback

If the standard BF density is pulled back by the hard identification \(A_\mu^u=h_{\mu u}\) and \(C_3^u\) is an independent three-form, varying it yields \(dA^u=0\). For each channel the explicit old wave \(h=e_2\odot u\) at \(p=e^0+e^1\) solves the literal old Euler equations but has \(F_{02}^u=1\). The pulled-back BF equations would discard it. A nonzero overall coupling or a different scalar/triplet insertion does not remove this particular multiplier equation in the unmodified density.

The result is a source-specific prefit exclusion, not a no-go for BF couplings with different equations, nonzero ordinary-section linear-spinor variations, or other fermionic gauge complexes. Further work needs a source that supplies new nonredundant rows **and** preserves the independent ordinary metric-vector curvature. Do not fit this BF pullback or reopen the boson-only floor.

[Receipt](p05_doublet_vector_linear_candidate-20261202.json): 93ecb915777777d95997479e4c321261819194ae1c30f64eab0cd45e6566a1fc. Two runs were byte-identical.

    PYTHONDONTWRITEBYTECODE=1 python3 scripts/offshell11/p05_doublet_vector_linear_candidate.py
