# Exact splitting obstruction of the frozen ordinary vector gauge

20 November 2026. The unchanged ordinary vector gauge is a free, injective arrow into the actual frozen \(H_{320}\oplus\Psi\) source. The class of its source inclusion is killed by the **square of the momentum origin ideal**, and by no smaller ideal. This is an all-order assertion for right-PBW maps, including maps not initially required to be Lorentz equivariant. It is about the actual vector arrow, not the separate Einstein potential extension or the missing matter arrows.

## Explicit simple-pole projector

Normalize the verified source arrow \(K_v:\Xi\to L\) by
\[
h(K_v\xi)_{ab}=p_a\xi_b+p_b\xi_a.
\]
Its scalar slot is a nonzero multiple of \(p\cdot\xi\). The polynomial trace-reversed metric divergence
\[
J_h(x)_b=p^a h(x)_{ab}-\tfrac12 p_b\operatorname{tr}h(x)
\]
satisfies \(J_hK_v=q I_\Xi\), where \(q=p^2\). Thus \(P_v=K_vJ_h/q\) is a right-linear projector onto the actual vector gauges away from \(q=0\), with one central pole. Its numerator has a nonzero reduced null reading: on the independent scale, \(J_h\) gives a nonzero multiple of \(p_b\), and the metric of \(K_v(p)\) is \(2p_ap_b\). This particular pole therefore does not cancel. The numerator obeys \((K_vJ_h)^2=qK_vJ_h\). The vector image is \(q\)-saturated inside \(L\) by the exact ordinary-kernel decomposition; consequently it is the single \(q\)-saturation of that numerator's image.

For comparison with the [full ordinary kernel presentation](physical-fk-frozen-ordinary-saturated-kernel-20261120.md), choose the reference invisible projector to vanish on the vector image by replacing it at the reference point with \(P_*(1-P_{v,*})\). The trace-reversed metric divergence vanishes on all invisible shifts. After the same transport and stabilizer average, the two projectors have zero cross products. Their sum projects onto the entire ordinary curvature kernel, with pole order at most nine, not the product bound ten.

## Quadratic momenta give regular retractions of multiplication

Let \(e_v\) be the extension class of \(0\to\Xi\xrightarrow{K_v}L\to L/\operatorname{im}K_v\to0\) as a right-\(\mathcal D\) sequence. A central polynomial \(f\) kills it precisely when there is a regular right-linear \(\rho:L\to\Xi\) with \(\rho K_v=fI\), by the connecting map for \(\operatorname{Hom}_{\mathcal D}(-,\Xi)\).

For any constant vector \(u\), the regular metric contraction
\[
x\longmapsto p(u)h(x)(u,-)-\tfrac12p\,h(x)(u,u)
\]
satisfies this requirement for \(f=p(u)^2\). Polarization spans all quadratics. Hence \(\mathfrak m^2 e_v=0\), where \(\mathfrak m=(p_0,\ldots,p_{10})\). These same formulas split the arrow on coordinate patches away from the vertex, including nonzero null momenta. The extension can be globally nonsplit although it admits those local sections.

## Why no nonzero linear momentum kills the class

If a nonzero linear momentum killed \(e_v\), Lorentz invariance and irreducibility of the vector representation would make the entire momentum-one space kill it. Choose these retractions linearly in \(u\). Their weight-relevant blocks have just **one \(D\)** on frame input and **no \(D\)** or momentum on scale input: the frame and scale blocks of \(K_v\) have weights one and two, respectively, and the required composition has weight two. Projecting to those two homogeneous blocks preserves the equation. The finite-dimensional orbit span of the candidate lifts and Lorentz complete reducibility then give a covariant linear-in-\(u\) lift. There is no assumption of covariance on an initial retraction.

At this weight the exact Lorentz count is two frame maps and one scale map. Indeed \(\operatorname{Hom}(V\otimes H_{320},V\otimes S)\) has dimension two; the scale map is \(u\Psi\). The frame maps can be taken as the symmetric and antisymmetric combinations of the two contractions
\[
u^aD^{\mathsf T}(\Gamma_aC)H_b,\qquad
u^aD^{\mathsf T}(\Gamma_bC)H_a,
\]
with the matched variance and common nonzero Eq. (25) normalization. The symmetric combination is the frame part of \(h(u,-)\). The antisymmetric combination has a nonzero exterior \(D^2\) coefficient after composing with the actual projected vector gauge. In the spatial input and output axes \((u,b,\xi)=(1,2,3)\), the projected term is the difference of
\[
(\Gamma_1C)\Gamma_{2,*}\Gamma_{3,*}\quad\hbox{and}\quad
(\Gamma_2C)\Gamma_{1,*}\Gamma_{3,*}.
\]
Its literal \(D_0D_1\) wedge coefficient is \(4\) before multiplying by the nonzero projection factor \(-1/11\) and the common metric phase. The exact replay binds the charge matrix, dual gammas and this coefficient. No corresponding \(D^2\) term occurs in the metric or scalar compositions. These two frame maps are therefore independent and exhaust their two-dimensional space. To match \(p(u)I\) the antisymmetric coefficient must vanish.

The remaining possible composition is
\[
a\,[p(u)\xi+p\,(u\cdot\xi)]+b\,u\,(p\cdot\xi).
\]
It cannot be \(p(u)\xi\). For two distinct spatial axes \(i,j\), using \(u=p=e_i,\ \xi=e_j\) in output \(j\) forces \(a=1\), whereas \(u=\xi=e_i,\ p=e_j\) in the same output forces \(a=0\). Thus no linear multiplier is possible. An ideal containing \(\mathfrak m^2\) but any element with nonzero constant term would be the unit ideal, which would also include the excluded linear terms. This proves \(\operatorname{Ann}_R(e_v)=\mathfrak m^2\) exactly.

This sharp statement neither lifts an independent matter gauge nor asserts that the potential-invisible extension has the same annihilator. It distinguishes the actual vector arrow, whose global regular complement fails only by an origin-supported class, from the strict matter obstruction and the independent canonical rank run.

[Exact vector-gauge arithmetic receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-ordinary-q-saturated-kernel-20261120/vector-extension-exact.json).
