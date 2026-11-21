# Unprojected auxiliary-spinor presentation of the coupled 320 kernel

**Status:** exact polynomial module equivalence and scalar-readout identity. It is not a generator bound, image-lattice calculation, gauge resolution or off-shell theorem.

Let \(E=(\Lambda^4V\otimes U)\oplus(V\otimes U)\), \(S\) be the 32-component spinor, and \(W=V\otimes S\) the 352-component vector-spinor target. Define
\[
\gamma:S\to W,\quad(\gamma\chi)_a=\Gamma_a\chi,\qquad
\tau:W\to S,\quad\tau(w)=\Gamma^a w_a.
\]
The Clifford relation gives \(\tau\gamma=11\,\mathrm{id}_S\). With the saved **unnormalized** projection \(P_{320}=11\,\mathrm{id}_W-\gamma\tau\), one has
\[
\ker P_{320}=\operatorname{im}\gamma,\qquad
\operatorname{im}P_{320}=\ker\tau,\qquad
P_{320}^2=11P_{320}.
\]
These are identities over the rational polynomial momentum ring and the split generic-null DVR, since \(11\) is a unit.
The [literal 352-by-352 split audit](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_aux_spinor_split_v1.json), SHA `0dc311850fb3076e5a4a546df376cb59a9b739d1823828121c8fd4d25f9889bf`, checks \(\tau\gamma=11I\), \(P\gamma=\tau P=0\), \(P^2=11P\), and a wrong-coefficient mutation in the pinned gamma frame.

Let \(u(A)\in W\otimes U\) be the unprojected three-gamma, one-\(D\) four-form map and \(V_a\) the vector superfield. Put \(M(A,V)=u(A)+D V\). The coupled source is \(C_{\rm mix}=\ker(P_{320}M)\). Introduce one odd spinor superfield \(\chi\) and define
\[
\widetilde C=\ker\!\left[
(A,V,\chi)\longmapsto u_a(A)+D V_a-\Gamma_a\chi
\right].
\]
Projection \((A,V,\chi)\mapsto(A,V)\) is a **polynomial \(Q\)-equivariant isomorphism** \(\widetilde C\simeq C_{\rm mix}\). Its inverse is \(\chi=\tau M(A,V)/11\). This adds no physical degree of freedom: \(\chi\) is uniquely determined on the kernel. It removes the target projector from the source equation and replaces it by 352 unprojected equations on 341 plus 32 source superfields.

The parity convention is essential. \(M\) contains one \(D\), so \(\chi\) belongs to the parity-shifted spinor module \(\Pi(S\otimes U)\). The odd-charge action on that shift is \(Q_{\Pi}=-\Pi Q\). With this sign, \(M Q=-Q M\) becomes an ordinary intertwining identity for the extended presentation. An unshifted \(\chi\) would give the wrong charge descent.

The [all-330-form gamma-trace audit](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_gamma_trace_identity_v1.json), SHA `3d8879980572f770ed205ef4543bfbdbe3f7cca388356e790ee2b298864718e6`, establishes the exact normalization \(\tau u(A)=4T(A)\), where \(T_\alpha(A)=B_{\alpha\beta}D_\beta A\) and \(B=C\Gamma_4\). Therefore every extended-kernel element obeys
\[
4T(A)=11\chi-\tau(DV).
\]
For each ordered four-form basis \(i_1\wedge\cdots\wedge i_4\), the raw \(u_a\) is the signed sum over deleting one \(i_r\). Contracting its vector index with \(\Gamma^a\) reinserts that index; the deletion and Clifford reordering signs cancel in all four terms, giving \(4C\Gamma_{i_1i_2i_3i_4}\). This derivation is independent of momentum, so the identity extends from the pinned gamma audit to the full polynomial superfield map.
The separately proved [divergence factorization](../results/direct_splitting_fourform330_d1_20261031/factorization.json) is \(\sum_\alpha D_\alpha T_\alpha(A)=2L_{330}(A)\) in the saved spinor-label convention. Combining them gives the exact **source-side scalar identity**
\[
8L_{330}(A)=\sum_\alpha D_\alpha\!\left(11\chi_\alpha-[\tau(DV)]_\alpha\right).
\]
The order of the odd derivatives and the same Weyl normalization as the saved \(L_{330}\) are essential. This identity explains where the scalar readout lives after the gamma-traceless equation: in the complementary spinor trace channel, not in the projected 320 target.

This auxiliary-spinor presentation is a better starting matrix for an exact Morita kernel computation or a finite regularity certificate. It does **not** imply that \(F_{\rm hat}L_{330}\) is nonzero on \(C_{\rm mix}\). It also does not identify the kernel's generators, show its scalar survives at the intrinsic generic-null fiber, specify gauge equivalences, or establish off-shell closure.

An origin degeneration prevents a shortcut from generic rank to a free resolution. At \(p=0\), every \(D_\alpha\) is a theta-lowering derivative. The projected \(W_{320}\) target at top theta degree 32 cannot be hit by either \(u(A)\) or \(DV\); the added \(\gamma\chi\) occupies only the complementary 32-dimensional gamma-trace channel. Thus the unprojected presentation has a cokernel of dimension at least 320 at the origin. Any determinantal or regularity argument must account for this rank-drop locus rather than assume a globally surjective matrix.
