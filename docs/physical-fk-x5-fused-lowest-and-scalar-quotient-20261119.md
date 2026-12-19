# Scalar gauge image and fused lowest-seed refinement

19 November 2026. This note concerns the fixed source spinor and the first-derivative gauge laws that preserve \(V=D^\alpha\Psi_\alpha\).

## Source quotient off the momentum vertex

Let \(R=\mathbb Q(i)[p_0,\ldots,p_{10}]\) and let \(\mathcal A\) be the PBW algebra of the 32 covariant derivatives over \(R\), with \(\{D_a,D_b\}=2B_{ab}(p)\). Work with columns of the free right \(\mathcal A\)-module. Use the invertible charge pairing to put the scalar readout in the form \(L(\Phi)=\sum_a D_a\Phi_a\).

After that change, the three families \(G_1,G_2,G_5\) give the symmetric coefficient matrices in the substitutions \(\Phi_a=\sum_b M_{ab}D_b\lambda\). Their \(11+55+462=528\) matrices are independent by the Clifford basis computation, hence exhaust the symmetric \(32\times32\) matrices. For a symmetric matrix the scalar variation is \(\operatorname{tr}(MB)\lambda\). The literal primal scalar audit identifies its tracefree sector as the two free form families plus the transverse vector family. It extends to any base chart over which the trace equation and the Koszul generators are read with the same localized coefficients.

On a chart where \(b=B(t,t)\) is a unit, put \(D_t=\sum_a t_aD_a\). Then \(D_t^2=b\) and \(D_t^{-1}=D_t/b\). Complete \(t\) to a basis of source coordinates. For each other basis vector \(e_i\), the symmetric matrix
\[
M_i=b(e_i t^T+t e_i^T)-2B(e_i,t)t t^T
\]
has zero \(B\)-trace. Its column \(M_iD\) has sole nonpivot coordinate \(bD_t\) in row \(i\), which is a unit of \(\mathcal A\) on the chart. Consequently the 31 columns \(M_iD\) give a free right-\(\mathcal A\) frame of \(\ker L\): subtract their multiples to make the 31 nonpivot coordinates vanish, then invert \(D_t\) in the remaining scalar equation. The actual bracket supplies such a chart for each \(p_a\ne0\); the [native chart witness](../results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/source-scalar-gauge-kernel-chart-frames-20261119.json) checks all eleven pivot choices and all 341 polynomial tracefree generators.

Thus the image of these scalar-preserving gauge laws is **the full source scalar kernel at every nonzero momentum**, including every nonzero null chart. The quotient there is exactly the scalar semi-prepotential as a right-\(\mathcal A\) module, not an additional independent spinor source. This is an equality for the declared source gauges, not an assumption that physical supergravity picks all those gauges.

There is also a global statement about maps into a free polynomial operator module. A polynomial row \(T\) annihilates the declared source gauge image if and only if
\[
T=M L
\]
with \(M\) polynomial. Necessity holds locally by the kernel equality: on the \(b\)-chart, \(M=T_tD_t/b\) and \(T_a=M D_a\). The factors agree over the fraction field by uniqueness. They have no poles away from the vertex and every PBW coefficient lies in the intersection of the eleven principal localizations \(R[1/p_a]\), which is \(R\). Sufficiency is immediate. This is a factorization of invariant polynomial maps, not a claim that the source quotient has no extra vertex-supported classes. A compact test is \(bT_a-T_tD_tD_a=0\) on any one of the proved charts: its global polynomial vanishing implies the same factorization because the target polynomial module is torsion-free and the other charts give the unique continuation. For a prospective \(X_5 A\) survivor, this gives an independent uncompressed test that does not require listing 55 transverse generators.

## Lowest-parameter device refinement

The [actual-row polarity certificate](physical-fk-source-vector-cyclicity-and-scalar-gauge-20261119.md#when-one-source-seed-suffices-corrected-dual-polarity) shows why lowest rather than highest parameters are needed when using the actual evaluated post-hook row. The fused GPU worker keeps the original Cartesian quartic, all three bands for the lowest \(G_2,G_5\) parameters, and all three bands for \(p_3G_1(u_1)-p_1G_1(u_3)\). It traverses each retained resident PBW stream once. The original canonical group is preflighted before removing absent lanes. The rank reader rechecks the exact PBW plan and each retained source transcript against the original.

The [device pilot](../results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/refinement-resident-pilot/verified.json) verifies **5,081,472 Gaussian residues**: all six genuine words of group zero, exact independent lowest-source CPU outputs, preserved Cartesian quartic bytes, and the same group-8 retained lane in widths three and one. The rank reducer adds the seven row sets together on one authenticated residual subspace rather than summing separate ranks. A controlled test distinguishes repeated rows, two independent residuals, and missing coverage.

The three-prime base bound remains **75 of 77** after completed group 23. The six outstanding cubic columns belong to groups 27 and 30. The remote continuation is queued behind their authenticated publication: recover the full modular base kernel, skip refinement if it is already zero, and otherwise run the fused worker only on the union of the surviving support columns. Any remaining modular candidate still requires a characteristic-zero operator identity and the actual physical equation test.

Group 27 subsequently completed and was independently authenticated. The free-vector lower bound rose to 74 and its scalar-preserving slice to 67. The combined scalar-preserving bound is still 75, with only the three group-30 columns outstanding. The fused continuation remains live and is waiting on this final cubic group.

The [full polynomial source and origin calculation](physical-fk-scalar-source-origin-20261119.md) extends the chart result. The literal 517 free two-form and five-form generators already give the complete polynomial scalar kernel, including at the level of the global module. After specializing that fixed gauge map to \(S/I\), the extra scalar-invisible classes are exactly \(I/\mathfrak m I\); recomputing the allowed tracefree vector gauges in the new base removes them.
