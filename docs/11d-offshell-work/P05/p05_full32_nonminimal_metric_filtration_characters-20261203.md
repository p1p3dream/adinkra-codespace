# Finite metric closure: literal top map and exact character sizes

**Result.** The first coupled joint-cubic closure problem is equivalent to one top-image test on genuine global polynomial primitives. Its natural compact closed target has dimension 42, and the two primitive domains have 45 and 772 compact dimensions before taking kernels. The exact character calculation does not give the rank of the top map. A global polynomial primitive of the prescribed top can be constructed if the cubics are dropped, so neither the active quotient nor closure alone supplies a dual obstruction.

## Binding the two primitive domains

Work in the ordinary gravitational pure-spinor ring, with the dual spectator retained. Write \(d_k=q_0+M_k\), with \(M_k\) the signed momentum wedge of the pinned convention. On the actual cone \(q_0^2=M_k^2=q_0M_k+M_kq_0=0\). Use the [joint cubic type filter](p05_full32_metric_joint_cubic_filter-20261203.md) only on the Lorentz-stable bidegrees: the degree-five input has the compact, weight \(-2\) vector slots, and the degree-seven input has the compact, weight-zero slots of \(1,\Lambda^2 V,S^2_0 V,(2,2)\).

The [bound zero-momentum resolution table](../../adynkra-11d-source-pairing-degree-gate-20260913.md) gives \(H_{\lambda^4,\theta^5}(q_0)=V\otimes S\) (the full vector-spinor antifield) and \(H_{\lambda^4,\theta^7}(q_0)=0\). The latter is the absence of a \((7,11)\) entry, not the absence of all internal-degree-11 Tor. The outgoing cohomology target for \(M_k\) in the degree-five test is \(H_{\lambda^5,\theta^6}(q_0)=S\), the spinor ghost antifield in bidegree \((6,11)\), before tensoring the spectator.

The [finite polynomial chain comparison](../../adynkra-11d-finite-koszul-comparison-20260913.md) identifies the induced map with the degree-one-momentum part of the ordinary component arrow: \(M_k\Phi_0+q_0\Phi_1=\Phi_0r^T(k)\) in this block. The [ordinary spinor gauge and its transpose](p05_full32_pure_spinor_full_first_normal_transport-20261203.md) are the gradient \(k_\mu\epsilon\) and the divergence \(k^\mu\psi_\mu^*\), up to their nonzero bound row identifications. The last equation of the first coupled system makes \([M_kY_5]\) vanish. The \(V\otimes S\otimes S^*\) cohomology has exactly two vector copies, since \(S\otimes S^*\cong\bigoplus_{r=0}^5\Lambda^r V\) and the scalar and two-form are the only such summands in \(V\otimes V\). On the compact weight-\(-2\) slots these are \(\ell_\mu\,1\) and \(\ell^\nu\Gamma_{\mu\nu}\). Their divergences are proportional to the scalar \((k\cdot\ell)1\) and the bivector \(k^\mu\ell^\nu\Gamma_{\mu\nu}\); these are nonzero and independent in \(S\otimes S^*\). Therefore \([Y_5]=0\).

Spin(11) complete reducibility now gives a genuine global primitive \(A_6\) at \(\lambda^3\theta^6\) in the vector slots, with \(Y_5=q_0A_6\). Because the little-group null rotations fix \(k\), \(M_k A_6\) obeys the same joint cubic constraint. The residual \(Y_7-M_k A_6\) is \(q_0\)-closed and joint-cubic. The zero \((7,11)\) entry and an equivariant splitting in the full bidegree give \(B_8\) at \(\lambda^3\theta^8\), in the four allowed types, with
\[
Y_5=q_0 A_6,\qquad Y_7=M_k A_6+q_0 B_8 .
\]
Conversely every such pair solves both closure equations and the nine cubics. In fact the pair is the first two coefficients of the genuine Euler polynomial \(d_k(A_6+B_8)\); its theta-nine term is \(M_k B_8\). This is not a claim about the prescribed top at theta nine, other charge-word conditions or Lorentz descent.

Consequently the literal finite test is
\[
T(M_k A_6+q_0B_8)=-T(\Theta y_6)
\]
with the same \(A_6\) in any other constraints on \(Y_5=q_0A_6\). No lifting of a reduced-slice kernel is assumed. The result is independent of choosing a splitting: if \(q_0 A_6=0\), \(M_k A_6\) is already in the allowed \(q_0 B_8\) image, so these 16 redundant \(A_6\) directions can be eliminated together with the \(q_0 B_8\) kernel.

## Exact active orders and target compression

In the radical-spectator half, \(\theta_{\rm rad}^6\) forces zero radical lambdas. For \(T(M_kA_6)\), only \(\lambda_{\rm act}^3\theta_{\rm rad}^6\) in \(A_6\) contributes, since \(M_k\) adds only active theta and lambda. For \(T(q_0B_8)\) only \(\lambda_{\rm act}^3\theta_{\rm rad}^6\theta_{\rm act}^2\) in \(B_8\) contributes: contracting a radical theta would need seven radical thetas, which the count excludes. The top is thus active order four, in \(\lambda_{\rm act}^4\theta_{\rm rad}^6\theta_{\rm act}\), with the remaining closure target terminating at active order five. The two global primitive domains encode all lower-order freedoms and impose all eleven cone relations before projection.

The [character receipt](p05_full32_nonminimal_metric_filtration_characters-20261203.json) counts the exact global source spaces and literal target. It uses signed permutations in the Weyl formula with doubled weights, \(\Gamma_3=\operatorname{Sym}^3 S-V\otimes S\) from the absence of a degree-three syzygy, and the single active quadric in the extremal lambda slice. The compact-vector width of \(A_6\) is 45. The four \(B_8\) widths are \(12,153,124,483\), totaling 772. The exact Koszul tails on those bidegrees give widths 29 and \(8,105,82,319\), respectively, after removing \(q_0\) kernels. Thus the test can use 29 coupled columns and 514 \(B_8\) image columns before top projection. These are not top-image ranks.

There are 49 compact literal top coefficients. Their \(q_{0,\mathrm{act}}\) target has 7 invariants, and the map onto it is surjective: over the one-quadric active ring the positive-degree polynomials are generated by the active lambdas, and taking compact invariants is exact. Thus the closed target dimension is 42. Both candidate images and the prescribed source are in this kernel. For \(T(M_k A_6)\) this also follows from \(q_{0,\mathrm{act}}M_k\) on the active cone. For the prescribed source, \(q_0y_6=0\), and no higher radical-theta slot can contribute to the \(q_{0,\mathrm{act}}\) equation on its extremal part.

## Explicit unrestricted polynomial lift and the unsolved step

For comparison, let \(f=-T(\Theta y_6)\), lift its active polynomial coefficient to \(f'\) before imposing the one active quadric \(Q_{\rm act}\), and set \(q_{0,\mathrm{act}} f'=Q_{\rm act} h\). Here \(h\) has active lambda degree three, and the radical six-theta word has even degree. Put \(D_{\mathrm{act}}=\sum_i\theta^i_{\mathrm{act}}\partial_{\lambda^i_{\mathrm{act}}}\). Then
\[
 B^{\rm unrestricted}_8
 =\frac{1}{5}D_{\mathrm{act}}\left(f'-Q_{\rm act}\frac{D_{\mathrm{act}}h}{3}\right).
\]
The expression inside parentheses is closed before reduction by the Euler identities at degrees three and five. Choose the lift equivariantly for the compact group, which is possible by reductivity in the finite coefficient degree. Regard this expression as a polynomial in the full cone with the same spectator and six radical thetas. Then \(T(q_0B^{\rm unrestricted}_8)=f\), since \(q_{0,\mathrm{rad}}\) lowers the radical theta degree. This is a single global, compact polynomial lift of the top and gives genuine closure, but the primitive is not certified to be joint-cubic. Its projection to the four allowed ambient types could change the top.

The missing computation is the map from the **genuine global allowed isotypes** into the 42-dimensional closed top, including the shared \(A_6\) source conditions when present. The unrestricted active \(B_8\) top space has 128 compact dimensions; using all 128 as though they lifted to the four global types would silently drop the cubics. No literal images spanning those global isotypes, preimage for the whole top, or annihilating dual have been obtained.

Checker: p05_full32_nonminimal_metric_filtration_characters.py.
