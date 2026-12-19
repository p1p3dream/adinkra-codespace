# The exact missing ordinary gauge module of the frozen strict source

19 November 2026. Let $R=\mathbf Q(i)[p_0,\ldots,p_{10}]$ and use the ordered PBW basis for operator coefficients. This result concerns the unchanged literal metric and the strict relation $\psi=\psi(A_3)$. It is independent of both hooks and of any derivative-degree bound.

## Exact obstruction, rather than a list of failed lifts

The [all-order ordinary kernel proof](physical-fk-frozen-ordinary-kernel-factorization-20261119.md) gives
$$
\ker F_{\rm ord}=\operatorname{im}K_{\rm vec}\oplus\ker(h,A_3)
$$
on the frozen source. Since the literal gravitino is derived from $A_3$, the second summand has zero image on every ordinary component potential. The first induces the complete ordinary vector gradient. The [independent ordinary component complex](physical-fk-ordinary-component-curvature-quotient-20261119.md) has exactly the vector, two-form and spinor gauge images. Hence the cokernel of the potential map from frozen curvature-preserving shifts into the component gauge image is exactly
$$
\mathcal O=\operatorname{im}(p\wedge:\Lambda^2_R\to\Lambda^3_R)
    \oplus\operatorname{im}(p\otimes I_{32}:R^{32}\to R^{11\cdot32}),
$$
tensored with the free PBW coefficient module. No nonzero ordinary polynomial matter gauge direction lifts in the strict source, not merely the lowest modes or some chosen gauge representation. This statement also holds after any flat localization of the polynomial base.

## Presentation and counts

Assign all target potentials momentum degree zero. The regular sequence $p_0,\dots,p_{10}$ gives the exterior Koszul resolution of the first gauge image; the spinor gradient has no parameter relations. Their direct-sum minimal resolution, before multiplying by the PBW basis, is
$$
0\to R(-3)\to R(-2)^{11}\to R(-1)^{87}\to\mathcal O\to0.
$$
All matrix entries of the differentials lie in the origin ideal. Consequently there are exactly **87** generators in degree one, **11** first relations in degree two and **1** second relation in degree three. The Hilbert series is
$$
\frac{87t-11t^2+t^3}{(1-t)^{11}}.
$$
The generic missing rank is **77**, split into 45 three-form gradients and 32 gravitino gradients. The 87 generators count at the origin is a module statement: it is not the rank of the numerical gauge matrix at zero momentum.

Restricting this **target module and presentation** to $R/(p^2)$ is exact. Each summand and its ambient quotient are torsion-free over $R$: the latter embeds into the next exterior module by exactness. Thus multiplication by $p^2$ is injective in the relevant two-term base-change sequences. This does not identify the kernel of the frozen source after the nonflat mass-shell specialization. The fixed-null results show that additional source directions can appear there.

## Necessary size of a changed source that retains the old extraction

Suppose an enlarged free source is $M_{\rm old}\oplus E$, and its potential map agrees with the frozen strict map on $M_{\rm old}\oplus0$. Localize to the central fraction field. If the enlargement realizes the entire ordinary gauge image, its curvature kernel maps onto the missing quotient $\mathcal O$. That map factors through the projection of the curvature kernel to $E$: two lifts with the same $E$ component differ by a curvature-preserving old-source shift, which maps to zero in $\mathcal O$. Therefore the added generic source capacity is at least the rank of $\mathcal O$.

In particular, an enlargement by free superfield components needs at least **77 additional components by rank** if it keeps the frozen restriction on the old fields. Equivalently, the bound is $77\cdot2^{32}$ over the central fraction field when counting every PBW coefficient. This is a necessary dimension bound, not a sufficient representation choice or a construction. It does not apply to replacing the old extraction instead of extending it.

The [exact receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-strict-missing-gauge-module.json) binds the timelike strict injectivity evidence, the independent ordinary component charts, and coefficientwise tests of the exterior square and chart homotopy. The Koszul and rank-factorization arguments above establish the scope of the obstruction.

If the enlarged free source is also required to fill the **entire independent ordinary off-shell curvature target**, the [complete generic joint rank](physical-fk-frozen-timelike-metric-rank-20261119.md#exact-characteristic-zero-result) strengthens the necessary count to **362** additional free components, using both parities. The rank-77 obstruction above remains the correct count for the missing ordinary gauge variations alone. The stronger count requires both the unrestricted curvature target and preservation of the old extraction.

The [literal source-tower minimum](physical-fk-frozen-gauge-tower-minimum-20261119.md) considers the gauge-lift problem with the unchanged two-stage form parameter tower acting already on the source. In this stricter presentation the generic lower bound of 77 is not attained. A free Lorentz-equivariant supplement preserving the old extraction has a sharp minimum of **197** for the ordinary gauge lift alone. It must have an algebraic three-form head, and the attaining extension changes the source without supplying the frozen descendant.

For full **global polynomial** coverage of the independent ordinary curvature target, the [augmentation and exact section](physical-fk-global-ordinary-minimum-extension-20261119.md) give the sharp minimum **582** and an executable changed-source realization. This is a stronger target than generic coverage or gauge lifting. It changes the descendant, retains the literal parameter tower and uses all 583 ordinary algebraic heads, one of which is already supplied by the old scale.

For **no added curvature**, the [exact pure-gauge repair analysis](physical-fk-frozen-pure-gauge-repairs-20261119.md) attains rank 77 with the constrained missing module itself and attains the minimum 87 with free fields and a changed source parameter tower. It also computes exactly how the constrained specialization differs from the actual ordinary gauge image on the nonuniform origin base.
