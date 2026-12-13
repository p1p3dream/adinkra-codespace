# The full ordinary first-normal isomorphism transports to minimal pure-spinor cohomology

**Result.** On the pinned unramified normal trait, the archived polynomial comparison transports the ordinary first-normal isomorphism \(44+84\mid128\) to
\[
 \beta_Q:H^3(Q_k)\longrightarrow H^4(Q_k),\qquad
 [X]\longmapsto[Q'_0X]
\]
in the **minimal polynomial pure-spinor complex**. This uses the actual field-gauge quotient and the actual Noether identity kernel. It is not a new coefficient expansion, a computation of the absolute regulated BV pairing, or an ordinary finite off-shell formulation.

## 1. Normalization and archive join

Use \(k=(e_0-e_1)/2,\ \ell=(e_0+e_1)/2,\ p=k+\delta\ell\), so \(p^2=-\delta\) and \(p_0=(1+\delta)/2\) is a unit. The curved lift's [binding](../../../results/component_cyclic_curved_lift_v1/report.json) records the raw Euler payload \(\mathrm{EQSUSYP1}\) with SHA-256 \(478137027af1a25e2582b7519317a6786700c3f84e45b12c4f3385320bd14b3e\). This is exactly the raw input of the [ordinary unramified Smith computation](p05_full32_ordinary_unramified_smith-20261203.md), not merely a kinetic with matching dimensions or proportional equations. The [equation diagram](../../adynkra-11d-equation-complex-transpose-extension-20260912.md) and [Euler normalization join](../../adynkra-11d-linear-equation-bridge-20260912.md) specify the differential of the curved complex on its central arrows:
\[
 C_2\xrightarrow{G} C_3\xrightarrow{E}C_4\xrightarrow{G^\top}C_5,\qquad
 E=\operatorname{diag}(-K_{B,h}/4,\,-K_{B,A}/2,\,K_F).
\]
The Smith integral matrices on this trait are thus \(-16,-8,2\) times the respective \(E\) blocks, with these nonzero scalars removed in physical coefficient coordinates. The underlying \(C_4\) differential uses the ordinary coefficient transpose. For comparison with an opposite-momentum covector slot, \(G(-p)=-G(p)\), so its image and annihilator coincide with those used here. The even Euler symbol is even in momentum and the gravitino Euler symbol is odd; formal reversal signs do not change the identities or the simple elementary factors.

## 2. Reduce the actual gauge and identity complex

Over \(R=\mathbb Q[[\delta]]\), write \(W=C_3/\operatorname{im}G\) and \(W^\vee=\operatorname{Ann}(\operatorname{im}G)\subset C_4\); the latter is \(\ker G^\top\), not the full equation space. These are free and commute with the null specialization. To see this, use the time-coordinate pivots on the graviton, three-form and gravitino:
* \(h_{0\mu}\) is filled by the metric gauge with determinant \(2p_0^{11}\).
* For the form gauge, use \(\Lambda_{0i}=0\) after the genuine \(p\wedge\lambda\) reducibility change; then \(A_{0ij}\) is filled with determinant \(p_0^{45}\).
* \(\psi_0\) is filled with determinant \(p_0^{32}\).

All are units, also on the opposite trait. The form reducibility complex itself is exact on those parameter stages: contraction with a vector \(u\) such that \(p(u)=1\) is a homotopy for wedge by \(p\), and the metric and spinorial gauges are injective. Thus the left outer and parameter arrows are exact and split over \(R\); transposition gives the right Noether and reducibility splitting. The two identities \(EG=0\) and \(G^\top E=0\) identify the only residual complex with
\[
 W\xrightarrow{\widehat E} W^\vee
\]
in degrees three and four. Identifying \(W\) by the representatives with all time coordinates zero, the annihilator \(W^\vee\) is identified by **restriction of covectors to those representatives**. In particular evaluating the spatial submatrix of \(E\) is the actual quotient-to-annihilator map, not discarding independent equations. The three ranks of \(W\) are \(55,120,320\).

At the null fibre, \(H^3(d_k)=\ker\widehat E_0\) and \(H^4(d_k)=\operatorname{coker}\widehat E_0\). The archived exact Smith computation gives the unit ranks \(11,36,192\) and the crossing sizes \(44,84,128\). With each central kernel basis written as the rows of \(N\) in the fixed spatial chart, the normal map into the cokernel is represented by \(N\widehat E_1N^\top\). Restricting the output functional to the left kernel identifies that cokernel; \(E_0\) is symmetric in the coefficient chart. The unit block can change the residual kernel block only at order \(\delta^2\), since both mixed blocks vanish at order zero. In the archived integral scales the determinants of these three first-normal matrices are \(3^2 2^{124}\), \(2^{168}\), and \(3^{32}2^{128}\), respectively. They are nonzero after undoing the stated constant scales as well. Thus the component first normal is an isomorphism on the \(44+84\) bosonic and \(128\) fermionic physical sectors. With the chosen null frame these are the ordinary transverse traceless tensor, transverse three-form and gamma-traceless gravitino. Over \(R\) itself this residual complex has zero \(H^3\) and \(H^4\cong (R/(\delta))^{256}\); the field kernel being zero over \(R\) is consistent with its nonzero special-fibre kernel.

## 3. Transport both fibre cohomologies and the connecting map

The [finite Koszul comparison](../../adynkra-11d-finite-koszul-comparison-20260913.md) is a polynomial chain map
\[
 \Phi(p)=\epsilon\sum_{j=0}^{32}(-hV(p))^j i,\qquad
 Q_p\Phi(p)=\Phi(p)d(p).
\]
Its quasi-isomorphism proof uses the bounded theta filtration in the first comparison and the bounded free-resolution-index filtration in the augmentation comparison. The latter relies on the [bound exact zero-momentum resolution and published Betti completeness premise](../../../results/pure_spinor_explicit_resolution_v1/report.json), not on a generic-rank guess. The two polynomial contractions remain valid under the substitutions \(p=k\) and \(p=k+\delta\ell\), and modulo \(\delta^2\). This supplies the isomorphisms on **both** fibre groups \(H^3,H^4\). The polynomial maps are also equivariant for the transverse Spin(9) fixing the trait, so the indicated three physical types transport with the sectors. No full expanded 11D inverse or coefficient table is assumed.

For a \(d_k\)-cycle \(x\) in degree three, differentiating the chain identity gives
\[
 Q'_0\Phi_0 x=\Phi_0 d'_0x-Q_k\Phi'_0x .
\]
Thus \(\beta_Q\Phi_{0,*}=\Phi_{0,*}\beta_d\), with \(\beta_d[x]=[d'_0x]\) computed in the degree-four identity kernel modulo Euler image. Differentiating the square-zero identities shows that these maps are well-defined on classes; changing a first-order lift or initial gauge representative adds only a boundary. This is equivalently naturality of the first connecting map for reduction modulo \(\delta^2\). It proves the transported isomorphism for all the component modes in scope. The [unit \(A_{234}\) result](p05_full32_pure_spinor_three_form_first_normal-20261203.md) is one explicit normalized column, not the premise for extending its rank to other sectors.

## 4. Pairing scope and remaining join

The archived [minimal cyclic pairing convention](../../adynkra-11d-source-pairing-degree-gate-20260913.md) and its [binding](../../../results/finite_minimal_cyclic_source_comparison_v1/report.json) identify the minimal cohomological pairing **in their declared suspension and trace normalization**, \(\tau(\Phi(F_9))=-1\). The first-normal isomorphism above does not require the pairing argument; it follows already from the coefficient complexes. The cyclic receipt explicitly did not evaluate the actual nonminimal measure and regulator. To identify an absolute regulated opposite-momentum residue one still needs that normalization and an admissible source/gauge completion for the regulated theory. The separate high-theta detection is not that comparison. No claim is made here of no additional modes in a completed nonminimal space, pairing nondegeneracy for all allowable sources, or an ordinary finite off-shell extension.
