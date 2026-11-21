# A global finite bound for the frozen physical null image

19 November 2026. The verified frozen lift was previously a calculation on each nonzero null fibre. Over the **full exact mass shell** its only possible regular-image defect is supported at the vertex, and it is annihilated by the explicit bound \(\mathfrak m^{632}\). The little-group-equivariant split with the revised gauge submodule also transports algebraically over the punctured cone. Neither assertion creates an unchanged off-shell gauge operator.

The [refined chart and null-orbit argument](physical-fk-frozen-null-refined-lift-bound-20261119.md) improves the exponent **632 to 18**. The coarse construction below remains valid and gives the underlying punctured-cone and reflexive statements.

## Polynomial modules and the punctured cone

Work over the pinned characteristic-zero coefficient field, extending scalars for the normalized Clifford module if needed. Let \(R=k[p_0,\dots,p_{10}]/(p^2)\), \(\mathfrak m=(p_0,\dots,p_{10})\), and \(X=\operatorname{Spec}R\setminus\{0\}\). Let \(M\) be the finite free central coefficient module of the original \(H_{320}\oplus\Psi\) source and the regular PBW algebra. Let \(F_{\rm ord}\) be its unchanged strict ordinary curvature extraction. Define \(C\subset M\) by imposing the same output equations as the [full-null witness](physical-fk-frozen-physical-A3-socle-20261119.md#scope-of-the-resulting-physical-quotient): ordinary Euler, unchanged matter descendant, and the metric selector, without imposing additional hook-zero equations. Write \(\mathcal T\) for the corresponding independent ordinary curvature module with the algebraic and differential Bianchi constraints, and \(I=F_{\rm ord}(C)\).

The maps defining \(C\) and \(\mathcal T\) are polynomial kernels in free coefficient modules. On \(X\), their ranks and the image ranks are constant by covariance and transitivity on the nonzero null orbit. The fibre kernels therefore give locally free kernel sheaves there, rather than merely kernels that happen to be large on individual fibres. The authenticated nonzero-null lift maps onto the whole selected physical module at the reference point. Transport gives \(I|_X=\mathcal T|_X\), so \(\mathcal T/I\) is of finite length. This argument alone gives no exponent or proof of vanishing at the vertex.

## A chart lift with at most 64 powers of a null linear form

Fix null covectors \(p_*,n_*\) with \(p_*\cdot n_*=1\), and put \(a=p\cdot n_*\). On \(a\ne0\), write
\[
p=a p_*+v-\frac{v^2}{2a}n_*,\qquad v\perp p_*,n_* .
\]
An explicit orthogonal transport from \(p_*\) to \(p\) is the boost \(b(a)\), scaling \(p_*\) by \(a\) and \(n_*\) by \(a^{-1}\), followed by the null shear \(u(v/a)\) fixing \(n_*\). In spin coordinates, with \(t^2=a\), the boost is \(t\Pi_++t^{-1}\Pi_-\), where \(\Pi_+=\Gamma(p_*)\Gamma(n_*)/2\) and \(\Pi_- = 1-\Pi_+\). Each spin weight has multiplicity 16. The shear acts on spinors by
\[
1+\tfrac12\Gamma(v/a)\Gamma(n_*) .
\]
Its nilpotent part has image inside the common 16-dimensional kernel of \(\Gamma(n_*)\). It acts on vectors by a polynomial of degree at most two in \(v/a\). The [exact chart receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-global-lift-bound.json) checks the pinned linear and quadratic Clifford identities for this transport, the two boost multiplicities, and the common shear-image bound.

Use the antisymmetrized PBW basis for this degree estimate. It is related to any pinned ordered PBW basis by a triangular polynomial basis change with constant-unit diagonal. The Lorentz action on it is the exterior action of the 32-spinor. In every exterior degree its shear has degree at most 16, because a minor using more than 16 nilpotent-image columns vanishes. Its boost exponent in \(t\) is between \(-16\) and \(16\) by the two spin multiplicities. Thus these bounds hold uniformly across the full regular coefficient module.

Choose a coefficient-linear section at \(p_*\) of the known ordinary curvature image, extend it linearly to the whole ambient curvature space, and average it with the Spin central involution. The averaging leaves it a section. Conjugate this fixed matrix by the source and inverse target transport matrices. The following are conservative pole bounds, stated as a shear power of \(a^{-1}\) and a boost power of \(t^{-1}\):

| Block | Shear | Boost |
|---|---:|---:|
| PBW exterior coefficients alone | 16 | 16 |
| Source frame including PBW, contained in vector times spinor | 19 | 19 |
| Source scale including PBW | 16 | 16 |
| Riemann or four-form ambient curvature including PBW | 24 | 24 |
| Spinor two-form Rarita curvature including PBW | 21 | 21 |

These estimates hold for the inverse transport as well, and no gauge-fixed potential representative is used on the target. The conjugated section has pole at most \(129/2\) in \(a\) before descent. Central averaging makes every Laurent entry even in \(t\), since \(t\mapsto-t\) changes the lift by the Spin centre. Thus the descended matrix has integer pole order at most **64**. For every \(y\in\mathcal T\), multiplying its chart lift by \(a^{64}\) yields a polynomial element of \(C\) with curvature \(a^{64}y\). The equalities extend across the chart divisor as polynomial identities in the domain \(R\). Changing to the pinned ordered PBW basis introduces no further poles.

## Explicit saturation exponent at the vertex

Apply the chart bound to the ten null linear forms \(\ell_j=p_j-p_0\), \(j=1,\dots,10\), given by pairing with \(e^0+e^j\). Each \(\ell_j^{64}\) kills \(\mathcal T/I\). Put \(y=p_0\) temporarily as a scalar coordinate. In these coordinates the quadric relation is
\[
9y^2+2y\sum_j\ell_j+\sum_j\ell_j^2=0.
\]
It is monic up to a unit in \(y\), so \(R/(\ell_1^{64},\ldots,\ell_{10}^{64})\) is free with basis \(1,y\) over the truncated ten-variable \(\ell\) ring. Its top degree is \(1+10\cdot63=631\). Consequently
\[
\boxed{\ \mathfrak m^{632}\mathcal T\ \subseteq\ I\ \subseteq\mathcal T\ } .
\]
This is a finite guarantee, not a sharp exponent. It does not assert that the defect is nonzero, nor that all lower-degree physical sections lift. It rules out an unbounded regular-image failure along the old exact mass shell.

## The equivariant quotient transports too

The [fixed-fibre 6,400-image construction](physical-fk-frozen-null-equivariant-split-20261119.md) gives a gauge submodule invariant under the connected algebraic stabilizer \(\operatorname{Spin}(9)\ltimes\mathbb G_a^9\) and a section commuting with that stabilizer and the right PBW action. Its algebraic orbit transport defines a subbundle \(\mathcal G_X\) of the curvature kernel and a section of \(C|_X/\mathcal G_X\to\mathcal T|_X\). Both are independent of the chart representative for the transport, unlike the coefficient-linear section of the raw source used for the pole bound.

There is a unique saturated regular extension inside the old free source,
\[
G=\{m\in M:\ m|_X\in\mathcal G_X\}.
\]
It is a finitely generated reflexive \(R\)-module, stable under the right PBW action. Indeed its quotient in the free module is torsion-free, and the kernel then satisfies the depth-two condition over the normal quadric. The reflexive hull of \(C/G\) therefore inherits the direct physical summand by extending the punctured-cone projection and section. No claim of freeness of \(G\) is needed.

For the actual \(C/G\), rather than its reflexive hull, choose the reference coefficient-linear section used above to be a lift of the equivariant quotient section. This does not change the pole estimates. It follows that the equivariant section times every element of \(\mathfrak m^{632}\) already has representatives in \(C/G\). Whether the unmultiplied section lands there is a vertex question left open. The revised gauge equivalence is not the literal ordinary matter arrow \(K\); a curvature-preserving regular polynomial shift on the original off-shell strict source has identically zero literal matter potential and cannot specialize to this nonzero gauge image.
