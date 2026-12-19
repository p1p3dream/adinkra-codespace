# Dressed ordinary parameters still miss the frozen gauge image

19 November 2026. This addresses a possible escape from the undressed obstruction: replace the gauge arrows by differential dressings and ask only that their images agree with the ordinary component gauge images. Scope: the matched freely generated \(H_{320}\oplus\Psi\) source, its nonzero metric vector lift, and the exact Riemann and two hook constraints. The strict case fixes the already verified strict three-form and its projected gravitino extraction. No new source fields are introduced.

## Exact image equality fails without assuming a parameter presentation

Let \(\mathcal D\) be the ordered derivative algebra over the full momentum ring or its mass-shell quotient. An operator column in the source has \(H\) weight \(j\) and scale weight \(j+1\), since their contributions to the metric have weights one and zero, respectively. The coefficient weights are \(w(D)=1,\ w(p)=2\).

Consider the maximal possible pure-matter gauge image: take **every** polynomial source shift with literal metric variation zero, both hook variations zero, and both matter curvatures zero, regardless of how the shift is generated. Three verified facts control its lower weights:

1. The algebraic scale is detected by the metric.
2. The rank-352 weight-one metric map detects all algebraic \(H\) shifts and one-\(D\) scale shifts.
3. At the next weight the Riemann-plus-hook kernel is exactly the eleven metric vector lifts, each with an independent literal metric gradient. Thus no nonzero shift in this block has zero literal metric.

It follows that a source shift in the pure-matter vertical kernel begins at \(w(\delta H)\ge2\), \(w(\delta\Psi)\ge3\). This also holds modulo \(p^2\): in the disputed source blocks the metric and hooks **themselves** have weights at most two. Setting the literal metric to zero does not merely impose its Riemann tensor. Neither the metric nor those hook coefficients can gain a relation in these weights from the weight-four equation \(p^2=0\).

The allowed \(A_3\) block begins at \((3,2)\) in \((H,\Psi)\) and the general allowed gravitino block at \((2,1)\), by the fixed vector-gauge tests and parity. The strict gravitino block begins at \((4,3)\). Consequently the pure-matter shifts have output weights at least five for \(A_3\), four for general \(\psi\), and six for strict \(\psi\).

Both matter outputs are closed, so polynomial Koszul exactness gives their **ordinary gauge parameters** \(B_{\rm eff}\) and \(\epsilon_{\rm eff}\) with
\[
 \delta A_3=p\wedge B_{\rm eff},\qquad
 \delta\psi=p\epsilon_{\rm eff}.
\]
This exactness works on every PBW exterior coefficient and also modulo \(p^2\). Both curl factors have weight two. Thus the effective dressings have the following lower bounds:

| Effective parameter | Minimum dressing weight |
|---|---:|
| Two-form \(B_{\rm eff}\) | 3 |
| Spinor \(\epsilon_{\rm eff}\) with general allowed extraction | 2 |
| Spinor \(\epsilon_{\rm eff}\) with strict extraction | 4 |

In particular the maximal pure-matter source image lies in the positive-PBW part of the ordinary gauge module. The ordinary gauge module modulo its positive-PBW augmentation has exactly \(55\mid32\) independent generators, since their lowest coefficients are \(p\wedge B,p\epsilon\) and the form reducibility starts in positive weight. **All 87 are absent from the source image modulo augmentation.** This is a defect of exact polynomial image equality, not a rank estimate at one momentum. It does not assume polynomial freeness or covariance of a chosen gauge parameter presentation: the maximal vertical kernel was used. The argument already excludes an exact ordinary target gauge image, independently of whether a weaker, localized image is requested.

## Saturating the image on the nonzero null cone

For a stronger test, allow any number of copies of the ordinary vector, two-form and spinor parameter representations, arbitrary mixtures between them, and any globally regular Lorentz-equivariant local differential dressings. These are globally polynomial on the punctured cone by the preceding [regularity result](physical-fk-frozen-null-gauge-obstruction-20261119.md). Koszul factorization of the effective matter parameters can be chosen weight by weight and equivariantly. For a pure-matter lift, apply the minimum weights above directly. In the **strict** case, a lift with a metric gradient can first have its unique, regular vector gradient removed by the established vector lift; that lift has literally zero matter potentials. Thus the same argument bounds the matter gauge image of the full strict gauge candidate.

Fix a nonzero null \(p\). Let \(\ell(t)\) be the null boost with \(\ell(t)p=t^2p\). Compose Lorentz transport from the fibre at \(p\) to that at \(t^2p\) with the algebra isomorphism back to the fibre at \(p\) that sends each \(D\) generator to \(tD\). Call the combined action \(J(t)\). Use the antisymmetrized PBW basis so ordinary Lorentz transport acts on the exterior registers. Covariance and homogeneity give, for each dressing of weight \(w\) between parameter copies,
\[
 J_{\rm out}(t)\,T_p\,J_{\rm in}(t)^{-1}=t^w T_p .
\]
In particular each individual piece, and any collection of such pieces, raises the joint weight by at least the bound in the table.

The derivative spinor weights under the Lorentz transport have multiplicities \(16+16\) at \(-1,+1\). The additional dilation gives weights \(0,2\) on \(D\); the fixed null bracket has rank 16 and the weight-two block is precisely its radical. Thus the full PBW fibre has minimum joint weight zero with multiplicity \(2^{16}\). In the reduced null algebra, where all radical derivatives are set to zero, **every** PBW register has joint weight zero. The external covector parameters have weights \(+2,0,-2\), of multiplicities \(1,9,1\); the spinor parameter has weights \(-1,+1\), each of multiplicity 16. The effective two-form gauge parameter quotient by \(p\wedge\Lambda^1\) has only weights \(-2,0\), with multiplicities 9 and 36. Its minimum is unchanged by the quotient because the removed subspace contains a factor of the positive-weight covector \(p\).

The lowest input joint weight among the permitted parameter representations is \(-2\). Therefore:
- In the full null PBW fibre, the two-form output misses its entire weight-\(-2\) subspace and the spinor output misses its entire weight-\(-1\) subspace. The corresponding missing dimensions are at least \(9\cdot 2^{16}\) and \(16\cdot 2^{16}\) for operator columns. These are not counts of propagating polarizations.
- In the reduced null algebra the two-form effective parameter has maximum weight zero, but any output starts at least at \(+1\). Its ordinary gauge image is **zero**. For a general allowed pure-matter gravitino extraction the spinor output can only occupy the upper 16 spinor weights. In the **strict** extraction it starts at \(+2\), above the maximum \(+1\), and vanishes as well.

These are statements on the reference momentum and, by Lorentz covariance, the whole nonzero null orbit. They do not require that a two-form dressing preserve reducibility as an endomorphism: its projection into the ordinary effective two-form quotient already misses the required weights. They rule out repairing the strict ordinary gauge image by such regular dressings even if equality is only requested away from the origin. They do not rule out a nonregular map, a different geometry, or a different parameter representation on the localized target. For example, a new parameter representation able to reach the lowest strict target weights by this mechanism would need minimum boost weight at most \(-5\), and cannot be any of the original three representations. Such a localized repair would still not remove the exact polynomial augmentation defect on the same source.

The [exact input and boost receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/dressed-gauge-image-gap-20261119.json) pins the initial coefficient kernels, the strict extraction weights, and the literal null translation matrix. It verifies that the boost eigenvalues of its active and radical directions produce the required joint weights. This does not alter the fixed-family 77-column certificate or supply a frozen physical \(F,K\).

## A stronger hook obstruction independent of parameter representation

The literal hooks themselves rule out the missing lowest target weights, even for arbitrary source shifts at a nonzero null momentum. In the joint boost of the preceding section, the least \(H\) weight is \(-3\). It is the product of the negative null vector line and the negative dual-spinor weight space. Its 16 frame coordinates are the free spatial \(v=1\) ordinals 16 through 31 in the pinned dual frame basis. The scale has minimum weight zero. Any coefficient on this lowest \(H\) block has PBW joint weight zero, so only active derivatives occur in its coefficient and reduction modulo the radical is injective there.

The archived full hook dictionary was restricted to those sixteen frame coordinates and the sixteen active raw derivatives, using all 605 rank-two and 5,082 rank-five readouts. On the 256 formal \(D_d H_s\) registers the rank-two hook alone has rank 37; the joint two-hook coefficient rank is 247. Rank 247 alone would not prove that the frame vanishes. For **each** of the sixteen individual frame coordinates, exact elimination found a linear combination of sixteen original hook rows isolating one single \(D_d H_s\) with no other terms. A separate replay reads the pinned original operand bytes and reconstructs each unit row using only those rational combinations. In the active derivative algebra \(D_d^2=i\), so the isolated equation forces \(H_s=0\). The whole lowest frame block therefore vanishes in the kernel of the two hooks. The argument also applies before radical reduction, since the lowest input block injects into the reduced algebra and the hook operator is homogeneous of weight one.

Now the lowest ordinary two-form parameter has weight \(-2\). Its potential variation \(p\wedge B\) has joint weight zero. The \(H\)-to-\(A_3\) block starts at weight three, so only \(H\) at weight \(-3\) could contribute there. The scale block starts at weight two and cannot contribute at weight zero. Similarly, the lowest ordinary spinor parameter has weight \(-1\) and its potential variation \(p\epsilon\) has weight \(+1\). For the **strict** gravitino block the only possible contribution would again be \(H\) at weight \(-3\), because its weights are \((4,3)\). Thus **even an arbitrary operator column in the full fixed-null hook kernel cannot supply these two lowest ordinary gauge sectors**, without any assumption about its parameter representation or the existence of an equivariant polynomial lift. For the general lower-weight gravitino extraction the next frame block could contribute, so the parameter-independent spinor claim is confined to the strict extraction.

The [sixteen direct unit-row certificates](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/null-lowest-frame-hook-20261119.json) require no modular rank extrapolation. They use the fixed two hooks and the matched dual frame source, not the primal 77-column operators. Other source blocks, changed hooks, nonconstant curvature definitions, or different gauge target laws are not excluded by this fixed-source result.

The corrected [raw coefficient pilot](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/null-next-frame-hook-raw-pilot-typed-20261119.json) gives the next block's hook rank 2,019 and joint literal-metric-plus-hook rank 2,065 on 2,304 active-derivative registers plus scale. The 240 formal null directions do not give any actual field: the corrected first Clifford prolongation forces all 144 frame values to zero, as does the independent Fock solve.

The [corrected active-Clifford calculation](physical-fk-frozen-null-next-frame-clifford-20261119.md) gives zero common-field kernel in the next boost block. The [full-null grade argument](physical-fk-frozen-null-radical-nolift-20261119.md) then excludes the reduced ordinary matter arrows without assuming particular parameter representations.
