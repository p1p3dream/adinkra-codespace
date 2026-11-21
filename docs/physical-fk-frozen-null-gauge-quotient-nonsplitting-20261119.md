# What a gauge quotient must remove to split the frozen null multiplet

19 November 2026. The [frozen null physical curvature quotient](physical-fk-frozen-null-radical-extension-20261119.md) is nonsplit before taking any source gauge quotient. This note tests the actual ordinary vector gauge and identifies the smallest matter gauge image needed to obtain a right-PBW section at fixed nonzero null momentum. It does not install that image as an ordinary polynomial gauge law.

## The known vector gauge cannot repair the splitting

Let \(M_{\rm sel}\) be the selected strict source, \(F_{\rm sel}\) its map onto the normalized physical right module \(\mathcal T\), and \(\mathcal R\) the 16-dimensional null radical. For any right submodule \(G\subset\ker F_{\rm sel}\), suppose \(M_{\rm sel}/G\to\mathcal T\) has a right-PBW section. Lift the normalized generator to a single minimal active column \(x\) of \(M_{\rm sel}\). Then \(x r\in G\) for every \(r\in\mathcal R\), since \(\mathcal T\) is radical-annihilated.

If \(G\) preserves the **literal** three-form potential, then \(A_3(x)r=A_3(xr)=0\) for every \(r\). This puts \(A_3(x)\) in the top radical degree. The [mandatory lower-tail theorem](physical-fk-frozen-physical-null-required-gauge-tail-20261119.md) rules out precisely this situation. With the unchanged strict gravitino projection, no top-only three-form potential, even after adding a top-degree ordinary form gauge representative, gives the normalized physical curvatures. The transverse top term supplies only \(7/12\) of the needed Rarita curvature. Hence the nonsplitting survives **any** source quotient that preserves literal \(A_3\), not just a particular presentation of the vector gauge.

For the actual available vector gauge there is also an independent check. In a chart \(p(n)=1\), \(r_n(h)=h(n,-)-p\,h(n,n)/2\) is a right-PBW retraction of the ordinary metric gradient. Since the verified source arrow \(K_{\rm vec}\) induces that exact gradient, \(K_{\rm vec}r_n L_h\) is a projector on the selected source. A section after dividing by the vector gauge would lift by its complementary projector to a section before dividing, contradicting the [raw nonsplitting result](physical-fk-frozen-null-radical-extension-20261119.md). The exact replay checks all 11 gradient columns and all 66 symmetric metric projector columns at the null reference.

## A sharp matter-image bound at one null fibre

Assume now that \(G\) is stable under the compact \(\operatorname{Spin}(9)\) subgroup, but do not assume covariance of the proposed right section. Identify the active algebra with \(\mathrm{Mat}_{256}\) and its action under \(g\in\operatorname{Spin}(9)\) with conjugation by \(S(g)\). On the chosen primitive column \(M_{\rm sel}e\) use the compensated action \(x\mapsto g(x)S(g)\). It preserves that column and is the ordinary left active spin action together with the external and radical actions. It transports radical multiplication equivariantly. The normalized generator in that column is invariant. Since \(G\) is stable under \(g\) and right multiplication by \(S(g)\), averaging \(x\) over the compact group preserves both \(F_{\rm sel}x=u\) and \(x\mathcal R\subset G\).

For this averaged lift the map
\[
\mathcal R\longrightarrow A_3(G)e,\qquad r\longmapsto A_3(xr)
\]
is nonzero by the lower-tail theorem and is equivariant. The radical is the irreducible 16-dimensional spinor, so the map is injective. Stable right action of \(\mathrm{Mat}_{256}\) turns sixteen independent columns into sixteen simple multiplicities. Therefore any such splitting quotient needs
\[
\dim A_3(G)\ \ge\ 16\cdot256=\mathbf{4096}
\]
in its literal three-form gauge image. These outputs are ordinary exact three-forms at fixed \(p\), since they are curvature-invisible. The number is a module dimension on that null fibre, not a count of independent Lorentz gauge parameters or a global polynomial size bound.

The bound is attained in this category. For the actual normalized height-two lift \(x_*\), take \(G_*=(x_*\mathcal A_p)\mathfrak r\). The right cyclic submodule from the [extension replay](physical-fk-frozen-null-radical-extension-20261119.md#the-exact-first-radical-layer-of-a-lift) becomes the simple physical module after dividing by \(G_*\), giving a right-linear section of the quotient. The invariant trial tensors make \(G_*\) stable under the compact group. Moreover the literal \(A_3\) map is injective on \(G_*\): the [new coefficient receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-gauge-quotient-nonsplitting.json) uses 7,552 collected zero-radical operator records to check \(A_{023}=A_{123}\) in the degree-15 tail and finds rank 16 in the Fock rows of that single form component. Both Gaussian specializations of 65,537 give the nonzero minor 9,463. This checks the actual pure-gauge potential, not a curvature sketch.

If covariance of the **submodule being quotiented** is required under the connected null little group, close \(G_*\) under the nine null rotations. This stays in the curvature kernel and does not increase its \(A_3\) image. The tail data have no \(p\wedge n\) component, so \(A_3(G_*)\) lies in \(p\wedge\Lambda^2 V_\perp^*\) at top radical degree. Null rotations fix this external form subspace: they fix \(p\) and change transverse covectors only by multiples of \(p\). They act trivially on top-radical regular coefficients because on the spinor derivative space they fix the radical and act as the identity modulo it. All 288 Clifford action cells and 324 exterior form controls were checked. Thus \(4096\) remains sharp for the **matter image** of an invariant submodule allowing a right section. The full submodule may be larger, and the proof does not assert that the section itself is equivariant under null rotations.

The attaining quotient changes what is identified as gauge and is defined at fixed nonzero null momentum. It neither supplies independent ordinary matter gauge arrows nor proves that the added source gauge submodule extends polynomially through the vertex. It locates why vector gauge and potential-invisible redefinitions cannot extract the irreducible physical multiplet as a direct summand.

The [equivariant-section continuation](physical-fk-frozen-null-equivariant-split-20261119.md) imposes covariance of the section itself, not just its gauge submodule. This forces a second, vector-type translation image in addition to the radical spinor. The sharp literal three-form image for that stronger split is 6,400 at the fixed fibre.
