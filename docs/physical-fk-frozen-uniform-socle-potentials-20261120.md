# The frozen last-band curvature kernel modulo ordinary gradients

20 November 2026. Over \(B_N=k[p_0,\ldots,p_{10}]/\mathfrak m^N\), the original typed source reaches **all** curvature-flat potential classes supported in the last momentum band that satisfy the three uncurled laws. This includes the strict gravitino relation. It is a calculation of potential classes, not nonzero curvature or a construction of the generic source gauge arrow \(K\).

## Exact target and its actual image

Set \(b=N-1\), and restrict to representatives with only this central degree. Additional multiplication by \(p\) vanishes. The curvatures and the momentum connection vanish, and the charge derivative acts by exterior insertion \(d_0\). Quotient the target fields by the **actual** homogeneous ordinary metric, form and spinor gradients, which act on separate physical indices and do not change PBW degree.

The reverse gravity law forces the gravitino class to the degree-32 PBW word \(\Omega\), because the common annihilator of exterior insertions is just that word. Its value \(v_{32}\) determines the entire degree-31 metric and three-form classes through the first gravity and uncurled three-form laws. Exterior insertion of a degree-31 word into the 32 charge outputs of the volume is an isomorphism. Thus there are unique degree-31 coefficients satisfying these laws with zero residual for any chosen representative of \(v_{32}\). A change \(v_{32}\mapsto v_{32}+p\epsilon\) changes these coefficients only by ordinary gradients, since the two maps to the laws send this change into the corresponding gradient. All lower PBW degrees of the metric and form vanish in the quotient by the same annihilator calculation; their top coefficients \(h_{32}\) and \(A_{32}\) remain independent.

The [exact replay](../scripts/fk/seal_frozen_uniform_socle_potentials.py) constructs those degree-31 coefficients for all **352** vector-spinor basis vectors and substitutes them into both uncurled rows. For the form law it gives \(C^{-1}d_0 A_{31}=W^2v_{32}/2\) exactly, not just modulo gradients. The strict gravitino extraction therefore gives the chosen spinor since \(T^2W^2/2\) is invertible. The unchanged curled descendant and all ordinary Euler equations pass because every curl is zero.

The frozen source realizes the full graph:

1. The degree-28 literal frame fills all **5,280** components of \(A_{31}\) at **zero** degree-29 metric, by 32 full-row-rank CUDA sectors modulo 257. This equals the characteristic-zero dimension \(32\cdot165\). All staged metric-kernel packets use frame only, with no scalar appropriation; this matters because the independent scale has its own nonzero three-form symbol.
2. The degree-30 frame and degree-31 scale supply the needed \(h_{31}\) by the [independent metric proof](physical-fk-frame28-leading-rarita-gate-20261120.md#degree-30-supplies-the-metric-term-needed-by-the-first-uncurled-law). Their matter symbols cannot contribute at this band because they would have exterior degree at least 33.
3. The verified [degree-29 frame](physical-fk-frozen-uniform-curled-image-20261120.md#2-the-literal-full-frame-attains-the-upper-bound) supplies all of \(A_{32}\) at zero metric and gravitino. The degree-31 frame and degree-32 scale supply \(h_{32}\): apply the [compact metric adjoint bound](physical-fk-frame28-literal-first-lift-20261120.md#why-only-one-coupled-source-image-remains) at complementary degree zero. Their matter response is again beyond exterior degree 32.

Multiplication by the homogeneous monomials of degree \(b\) transports the zero-momentum construction into the last band, with all positive-momentum corrections killed by truncation. No rank assumption about a lower band is used.

## Dimensions in the ordinary gauge quotient

Write \(s_j=\binom{j+10}{10}\) for \(j\ge0\), and zero otherwise. The independent \(h_{32}\) and \(v_{32}\) classes have dimensions \(66s_b-11s_{b-1}\) and \(352s_b-32s_{b-1}\), respectively. The symmetric and spinor gradients are injective on the preceding untruncated polynomial band. The form gauge rank follows from the exact exterior parameter resolution, so \(A_{32}\) contributes \(165s_b-55s_{b-1}+11s_{b-2}-s_{b-3}\). The joint dimension is
\[
583s_b-98s_{b-1}+11s_{b-2}-s_{b-3}.
\]
The first dimensions are **583, 6,315, 37,411 and 160,390** for \(N=1,2,3,4\). They measure nonzero ordinary potential classes with **zero** curvature, even after all three uncurled laws. The dimensions are exact for classes admitting a last-band representative. The [penultimate-band continuation](physical-fk-frozen-uniform-full-potential-20261120.md) classifies everything else in the strict target. These torsion classes illustrate why exactness of a polynomial gauge quotient cannot be inferred after nonflat base change.

[5,280-direction rank seal](../results/fk_eq40_20261031/physical-fk-frozen-uniform-socle-potentials-20261120/sealed.json), [operand and CUDA replay](../results/fk_eq40_20261031/physical-fk-frozen-uniform-socle-potentials-20261120/rank-replay.tar.zst), and [352-column exact graph receipt](../results/fk_eq40_20261031/physical-fk-frozen-uniform-socle-potentials-20261120/potential-graph-sealed.json).
