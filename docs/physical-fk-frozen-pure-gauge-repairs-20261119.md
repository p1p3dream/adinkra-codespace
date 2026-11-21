# Minimum curvature-invisible repairs of the missing ordinary matter gauges

19 November 2026. The frozen strict extraction misses both independent ordinary matter gauge images. There are two exact comparison repairs that add **no new curvature**. A constrained addition of rank **77** keeps the literal source parameter tower. A free addition requires **87** components and a changed source parameter tower; an explicit resolution attains all those bounds. Neither construction completes the original frozen off-shell \(F,K\).

## What every invisible repair must map onto

Let \(F_0\) be the old literal ordinary curvature extraction from \(H_{320}\oplus\Psi\), and \(L_0\) its potential map. Write \(e=p\wedge\). The [exact old obstruction](physical-fk-frozen-strict-missing-gauge-module-20261119.md) says the map from \(\ker F_0\) into the ordinary target gauge image contributes only the vector gauge, and no matter gradients. The missing module is therefore
\[
\mathcal O=\operatorname{im}(e:\Lambda^2\to\Lambda^3)\oplus\operatorname{im}(p:\Sigma\to V^*\otimes\Sigma),
\]
with regular PBW coefficients. It has generic rank \(45+32=77\), and its minimal generator and relation counts are \((87,11,1)\).

In any enlargement preserving \(L_0\) on the old summand, suppose each new field has zero ordinary curvature on its own. The added potential map then lands in the ordinary gauge image, by the independent global target complex. If a combined old and new shift lifts a target gauge, its old component must lie in \(\ker F_0\), since its new component produces no curvature. Projecting to the two matter gradients shows that the new source must surject onto \(\mathcal O\) by itself. Hence a constrained new module must have generic rank at least 77. A finite free new module must have at least 87 field coordinates: at the PBW augmentation the 87 minimal generators of \(\mathcal O\) remain independent in the quotient by the augmentation ideal times \(\mathcal O\). This is a module of first-order gauge generators, not the numerical gauge matrix at \(p=0\).

If the strict potential relation \(\psi=\psi(A_3)\) is demanded on the added fields too, an independent pure spinor gradient at unchanged \(A_3\) is impossible. Both repairs therefore keep the old extraction on the old fields but allow independent shifts of the new potentials. Since their added curvatures are zero, neither changes any curvature-level descendant equation on the old fields.

## Constrained addition retaining the literal tower

Take the added field module to be \(\mathcal O\) itself and include it in the two ordinary matter potential slots. It can be specified by the regular constraints \(eC_3=0\) and \(e\chi=0\), with \(\chi\) a spinor one-form, over the polynomial ring and over the exact mass-shell ring. Exterior Koszul exactness in these degrees identifies those constrained fields with the ordinary matter gauge image. Each old vector gauge still uses the original source lift; the new matter parameters send \((B,\epsilon)\) to \((eB,p\epsilon)\) in the constrained addition. The literal two-stage form parameter tower remains exact at the original degrees over either base, and the target gradient identity and \(F K=0\) hold.

The inclusion of this constrained addition is not a free algebraic three-form head. In particular \(K_B\) cannot factor through a regular map \(J:\Lambda^3\to\mathcal O\) with \(K_B=Je\): the first momentum grade would force the literal three-form projection of \(J\) to have an algebraic identity component, whereas every element of \(\mathcal O\) maps to a momentum-positive shift. This is precisely where the free-source factorization used in the [197-component literal-tower theorem](physical-fk-frozen-gauge-tower-minimum-20261119.md) does not apply. Under an arbitrary nonflat specialization, tensor the presented module \(\mathcal O\); do not redefine it to be the whole kernel of the specialized exterior map.

## Free addition with a changed source parameter tower

Add a free two-form field \(U\) and spinor field \(s\), with readouts \(A'_3=A_3+eU\), \(\psi'=\psi+p s\). Use an extra one-form source parameter \(\nu\), and resolve the pure shifts through
\[
\begin{aligned}
 K_0(B,\epsilon,\nu)&=(B-e\nu,\epsilon),\\
 d_1(\lambda,t)&=(e\lambda,0,\lambda-e t),\\
 d_2(r)&=(e r,r).
\end{aligned}
\]
Projection to the literal target parameters takes \((B,\epsilon,\nu)\mapsto(B,\epsilon)\), \((\lambda,t)\mapsto\lambda\), and \(r\mapsto r\). It is a chain map and realizes every ordinary target shift. The projected target shift does not depend on \(\nu\). Both source compositions vanish, and \(F'_\mathrm{ord}K'_\mathrm{ord}=0\) because the appended readouts are gradients. The ordinary vector source arrow remains a separate unchanged block.

The triangular changes \((B,\epsilon,\nu)\mapsto(B-e\nu,\epsilon,\nu)\) and \((\lambda,t)\mapsto(\lambda-e t,t)\) turn the added complex into split identity pairs. Hence it remains exact over every central base change. This is **not** literal reducibility with \(\nu=0\); the additional parameter is essential.

The matter parameter ranks \((98,12,1)\) are also minimal in the category that resolves the added free rank-87 field module and projects surjectively to the literal matter parameter tower at each degree. An exact free resolution ending in that free field module splits, so after augmentation it is still an exact vector-space complex. The literal target differentials are then zero. Surjectivity from the first relation level to the 11 target one-form relations therefore factors through the quotient by incoming relations; this quotient has dimension \(\dim P_0-87\), forcing \(\dim P_0\ge98\). Surjectivity to the one scalar target relation likewise needs at least one independent second relation, so \(\dim P_1\ge12\) and \(\dim P_2\ge1\). This count assumes the old vector block is not repurposed as part of the new matter resolution.

## Check on the nonuniform origin ring

The [literal coefficient replay](../results/fk_eq40_20261031/physical-fk-frozen-pure-gauge-repairs-20261119/sealed.json) emits both repairs and checks the new curvature-gauge compositions, parameter compositions and inverse basis changes. It also checks their behavior on the [length-24 central quotient](physical-fk-corrected-line-nonuniform-origin-survivor-20261119.md). Before multiplying by the common PBW coefficient multiplicity, the specialized constrained module has dimension **1,912** but its actual ordinary matter gauge image has dimension **1,451**. The kernel of the specialized potential inclusion has **429 form** and **32 spinor** directions. These are the specialization defect of the constrained presentation, not additional physical fields. At the scalar and one-form relation levels the literal specialized exterior tower has homology dimensions 1 and 65, respectively. The changed free source resolution remains contractible there.

In both repairs the new fields are entirely in the source gauge image and do not change the curvature image or the ordinary potential classes modulo target gauge. The old potential-invisible kernel also remains unchanged; the displayed ordinary parameters are not a free resolution of that entire old kernel. In particular the [120 curvature directions and 36 extra flat potential classes](physical-fk-corrected-line-nonuniform-origin-full-image-20261119.md) are neither created nor removed by these repairs. They solve a minimal **ordinary gauge lift in a changed source**. The frozen field content with its unchanged physical descendant, independent matter gauges and full off-shell target is still not constructed.
