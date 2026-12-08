# Saturating the equation image preserves the field kernel

**Result.** Replace only the degree-four target by the saturation of the actual equation image. On the pinned DVR this is a direct summand, preserves the field kernel and gauge after every base change, and retains exactly the ordinary first-normal equation space at null. It is preserved by the actual charges and transitions. The local target also glues as an ambient Spin-equivariant subbundle on the punctured momentum base. This does not construct a cyclic pairing or an action.

## Pinned DVR and its special fibre

Let \(R=\mathbb Q[[\delta]]\), \(K=\operatorname{Frac}R\), and \(D=d_J^3\). In degree four \(L^4=0\), so \(J_R^4=I_R^4\) is the ambient ideal fourth degree. Define
\[
 S_R=(\operatorname{im}D_K)\cap J_R^4
     =\{y:\delta^n y\in\operatorname{im}D\text{ for some }n\ge0\}.
\]
This is a finite saturated submodule of a finite free module: \(J_R^4/S_R\) is torsion-free over the DVR and hence free, so \(S_R\hookrightarrow J_R^4\) splits as an \(R\)-module map. Also \(S_R\subset\ker d_J^4\), since \(d_J^4\) vanishes on the image and its target is torsion-free.

Restrict the codomain of \(D\) to \(S_R\) and keep the same degree-two and degree-three maps. The inclusion of the new target remains injective after **any** base change, not only a flat one. Therefore the field kernel of the restricted equation map is exactly the former field kernel after that base change. The incoming genuine gauge is unchanged, so degree-three solution cohomology is unchanged too. This is a direct-summand statement, not reduction of a kernel on the assumption of flat cohomology.

The restricted equation cokernel is
\[
 S_R/\operatorname{im}D
    =H^4(J_R)[\delta^\infty]
    \simeq (R/\delta)^{256}
\]
by the [first-normal elementary divisors](p05_full32_cartan_first_normal_naturality-20261203.md). The equality follows because \(\ker d_J^4\) contains \(S_R\) and an equation class is torsion exactly when a nonzero normal power of its representative is an incoming equation. At the null point the restricted cokernel has dimension 256; it injects into \(H^4(J_k)\) since its vectors are closed and it contains exactly the same incoming boundaries. It contains \(\operatorname{im}\beta_J\), since an actual lifted null field cycle yields \(D j/\delta\in S_R\). Equality follows from the proved rank \(256\). The projection to \(H^4(A_k)\) restricts there to an isomorphism. Explicitly its right inverse is \(\beta_J((p_A)_*\beta_J)^{-1}\).

Only one division is needed: \(S_R=\{y:\delta y\in\operatorname{im}D\}\). For any lifts \(j_\alpha\in J_R^3\) of cycle representatives of a basis of the 256 null \(H^3\) classes, the classes \([D j_\alpha/\delta]\) are the basis of \(S_R/\operatorname{im}D\) given by the coefficient connecting isomorphism. Consequently adjoining just these 256 divided columns generates the saturation together with \(\operatorname{im}D\). Changing the lifted representative by \(\delta z\) adds \(Dz\) to a divided column, and changing the null representative by a boundary has the same effect after lifting that boundary. No choice of these generators affects the target.

Thus the new equation map has zero cokernel on the fraction field, and at null retains the ordinary equation space rather than the extra equation classes in the unrepaired \(H^4(J_k)\). Their sealed equation budget (upstream archive: `p05_full32_cartan_artinian_equation_surplus-20261203.md`) is 151296 total null classes, of which 151040 lie outside this 256-dimensional image, and 131072 classes on the non-null locus of the unrepaired complex. These are not state counts for the repaired or unrepaired fields.

## Actual operators on the target

For an odd charge the genuine pullback map satisfies \(\widehat Q_4D=-D\widehat Q_3\), so it preserves the unsaturated image. If \(\delta^n y=Dx\), then \(\delta^n\widehat Q_4y=-D\widehat Q_3x\); hence it preserves \(S_R\). The same argument, with the even sign, applies to the actual stabilizer maps. In degree four every one of these maps is already the ambient map on \(I^4\), because there is no relative equation slot. No new action is assigned by matching dimensions.

For an exact overlap chain isomorphism \(F\) with ambient spin \(P_U\), its degree-four map satisfies \(P_U D=D'F_3\). It and its inverse therefore transport the raw image and the saturated target. The equation transition itself is \(P_U\), without a relative correction. In particular it has the strict ambient spin cocycle and the exact ambient charge variance there. This is compatible with the field transition modulo genuine gauge, because \(D\) annihilates that gauge.

## Separate global subbundle check

The operations above on a DVR alone would not establish a subbundle on punctured momentum space. Here there is an additional argument using the [finite atlas](p05_full32_cartan_finite_atlas-20261203.md). Let \(\mathscr E\) be its field/gauge sheaf. The local \(D\)'s factor through \(\mathscr E\), and the exact chain comparison just described glues them as a symbol \(\mathscr D:\mathscr E\to\mathscr I^4\). The same statement on \(D(t)\) uses the canonical ideal retract, so no global strict model of \(J\) is needed. Take the globally defined candidate \(\operatorname{Sat}_t(\operatorname{im}\mathscr D)\) inside \(\mathscr I^4\).

* **Near each nonzero null point:** the seed matrices are polynomial in \(\delta\) after a fixed coefficient splitting of the underlying modules. Apply Smith over \(\mathbb Q[\delta]_{(\delta)}\). Its elementary orders agree with the completed DVR, and the finite change-of-basis matrices spread to a polynomial localization \(b(\delta)\ne0\) with \(b(0)\ne0\). A single root chart has coefficient ring \(\mathbb Q[s_i^{\pm1},v_1,\ldots,v_9,\delta]\) after expressing the remaining null coefficient through \(t=-2\delta\). The spin-root fibre products and the chosen transition opens are flat over this parameter. After removing unit pivots, the spread-out Smith equation block is \(t\) times a matrix equivalent to \(I_{256}\oplus0\), because \(t=-2\delta\). This matrix has rank 256 at null and generically, not merely a 256-dimensional quotient at the chosen fibre. The cone equation \(t\) is reduced (and is an independent polynomial coordinate in these root charts). Thus the base-changed form has unit and simple \(t\) image columns with a complementary free block. The base-changed \(S_R\) (using the spread-out model) is thus the intrinsic \(t\)-saturation on the chart and is a direct summand there. This proves both base-change compatibility for these overlaps and local subbundle status near null; it is not an assertion for arbitrary non-flat base change of the *operation of saturation*.
* **On \(D(t)\):** the relative presentation contracts and the equation image is exactly \(\operatorname{im} d_I^3\), since the other degree-three summand maps to no degree-four relative slot. Spin and simultaneous dilation carry these ambient ideal equations between all geometric non-null momenta, so the image rank is constant there. On the reduced base the constant-rank minors give a local direct summand of \(\mathscr I^4\). Saturation is vacuous because \(t\) is a unit.

The two descriptions agree on their overlap by the intrinsic image-and-saturation formula. The étale root charts and their deck components therefore descend the local subbundle, with the exact ambient equations transitions and the preserved ambient charge arrays. This is a target for a changed field/equation complex on the punctured base, not an assertion that the old \(H^4\) was all physical or that the new target is dual to the field quotient. In particular it supplies no local bilinear pairing, variational kinetic, source normalization, or conclusion at \(p=0\).

[Exact bindings](../evidence/p05_full32_cartan_saturated_equation_target-20261203.json) |
Binding checker (upstream archive: `p05_full32_cartan_saturated_equation_target.py`).
