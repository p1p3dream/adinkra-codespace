# The 582-component ordinary extension is minimal even for generic curvature coverage

20 November 2026. Keep the literal frozen \(H_{320}\oplus\Psi\) extraction on its original summand. A changed finite free Lorentz source that reaches the full independent ordinary curvature target at **generic** nonnull momentum, and lifts all literal ordinary gauge arrows as regular polynomial operators with the unchanged form gauge-for-gauge tower, needs at least **582 added components**. The known \(65+165+352\) construction attains the bound. The earlier dimension-only bound was 362; exact little-group multiplicities alone give 550, and the regular spinor gauge identity excludes every inventory from 550 through 581. This is a minimum in the stated changed-source category, not a positive construction with the frozen descendant.

## Compare generic potential multiplicities, not just ranks

The hypotheses require the enlarged potential map \(L'\) to be onto the independent ordinary potential module \(P\) at generic nonnull momentum. Given a potential in \(P\), first hit its curvature, then remove the remaining ordinary pure gauge by the specified source gauge lift. This uses the exact ordinary curvature kernel, and does not assume global potential surjectivity at the vertex.

For the old \(L_0\), the generic cokernel in \(P\) has two character contributions. Its projection to the ordinary curvature target has the [exact computed Spin(10) cokernel](physical-fk-frozen-timelike-metric-rank-20261119.md#what-a-fully-surjective-extension-would-require). Its kernel is the ordinary three-form and gravitino gauge images modulo the already lifted vector variation. The missing gauge characters are a spatial two-form of dimension 45 and a spinor of dimension 32, tensored with the minimal timelike Clifford carrier. This follows directly from the ordinary exact sequence after taking the quotient by the old image, and character additivity does not require choosing a gauge section. The two parity dimensions of the resulting potential deficit are **11,849,697** and **11,534,336** on one minimal timelike Clifford module.

Let \(H_0,H_1\) be the two parity characters of that Clifford module. A free source irrep \(E\) of parity \(e\) supplies \(H_{i-e}\otimes E|_{\operatorname{Spin}(10)}\) to parity \(i\). The calculation uses the usual tensor-even, spinor-odd convention. Even if wrong-parity generators are allowed, they cannot help: on their module the ratio of the Spin central sign to physical parity is \(-1\), whereas it is \(+1\) on \(P\). Equivariant parity-preserving potential maps therefore kill them. The comparison is necessary at generic momentum after restricting to a nonnull line and normalizing the Clifford bracket over a splitting field. It does not assume the extra operator preserves derivative weight.

Weyl dimension is monotone in the five nonnegative Dynkin labels. The full list of individual Lorentz irreps of dimension \(\le582\) has dimensions \(1,11,32,55,65,165,275,320,330,429,462\). The [exact replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-generic-ordinary-tower-minimum-20261120/exact.json) enumerates the pruned Weyl frontier and computes the restricted characters. Four doubled Spin(10) highest weights in the even deficit suffice:

| Needed weight | Irrep dimensions supplying it |
|---|---|
| \((6,6,6,0,0)\) | 165, 330 |
| \((12,0,0,0,0)\) | 65, 275, 429 |
| \((6,4,4,4,4)\) | 320, 330, 462 |
| \((10,2,2,2,2)\) | 275, 320, 429, 462 |

Each demand is one copy. No collection of size at most 549 covers these four rows, and \(65+165+320=550\) meets every individual multiplicity in the full deficit. This is only a character test, not a lift. For the exact literal form gauge tower, the [dual Koszul argument](physical-fk-frozen-gauge-tower-minimum-20261119.md) forces an actual \(165\)-dimensional algebraic three-form head. Below 582, the \(12e_1\) doubled row and the \((6,4,4,4,4)\) row then require 65 and one of 320 or 330: the alternatives 429, 462 and the combination with 275 are too large. The last row excludes 330 in that inventory, since its carriers cannot fit in the remainder. Thus every possible supplement below 582 must contain \(65+165+320\); the remaining at most 31 dimensions are only scalars and vectors.

## The literal spinor gauge excludes that inventory

Let \(T\) denote the constant gamma trace on the gravitino potential. A lift of the independent spinor gauge must satisfy
\[
                  T L'_\psi K_\epsilon=\slashed p\,\epsilon.
\]
Take operator weight two, with \(D\) of weight one and \(p\) of weight two. Products preserve weight under exact PBW ordering. The unchanged old \(L_{\psi}\) starts at weight three on the scale and four on the frame, because the strict \(A_3\) formula starts at weights two and three, respectively, and the strict gravitino readout is one additional charge. Thus none of the old source contributes.

There is no constant trace readout on the hypothetical added inventory: it contains no Lorentz spinor 32. There is also no constant entrance from \(\epsilon\) to any of its components. Only weight-one entrance followed by weight-one trace exit can contribute.

* The 65 is not in \(\Sigma\otimes\Sigma\), whose exact character is the sum of exterior vector forms of degrees zero through five, each once. The 320 is spinorial and is not in that tensor square either. Neither can carry this weight-one entrance.
* The exact form tower factors as \(K_B=J(p\wedge)\), with \(L'_\psi J=U_\psi(p\wedge)\) by the next dual Koszul step. At weight zero \(J_0\) spans the unique 165 head by the required literal form readout. Its gamma trace equation at weight one is \((T L'_\psi)_1 J_0+(T L'_\psi)_0 J_1=0\). The second term is zero because no constant trace readout exists. Thus the sole 165 cannot carry a weight-one **trace exit**, independently of how its other readouts are chosen.

The remaining scalar and vector routes are each multiplicity one at both ends. In fundamental charge coordinates \(d\) with skew charge pairing \(C\), the two compositions in the trace are proportional to
\[
                      d d^{\mathsf T} C,\qquad
                      \sum_a\Gamma^a d d^{\mathsf T}C\Gamma_a .
\]
All copies contribute two overall coefficients, one per route. For the coefficient of an exterior \(D_\alpha D_\beta\), replace \(d d^{\mathsf T}\) by \(E_{\alpha\beta}-E_{\beta\alpha}\). The literal check compares these two maps on all 496 charge pairs; for pair \((0,1)\), the trace matrix slots \((0,16)\) and \((2,18)\) have rows \((1,-1)\) and \((0,-2)\). Their determinant is \(-2\). The exterior contribution of the required \(\slashed p\,\epsilon\) is zero. Hence the coefficients of both routes must be zero. They then cannot supply its nonzero momentum contribution. This excludes all of the subthreshold inventories, allowing arbitrary higher operator weights and any number of scalar or vector copies that fit the budget.

## The attaining comparison

The [existing 582-component extension](physical-fk-global-ordinary-minimum-extension-20261119.md) adds the symmetric traceless metric 65, three-form 165 and independent vector-spinor \(352=320+32\). It has a global polynomial potential section and the exact literal ordinary gauge lifts and form tower, so it attains the new bound even under the stronger global reachability condition. The new result is that **weakening global reach to generic curvature reach saves no fields if the ordinary gauges still have to lift as regular polynomial operators with their original tower**.

This does not extend the comparison to a constrained supplement or altered parameter tower. It does not bound the number of auxiliaries in a formulation with a different ordinary target or extraction, and the attaining construction still changes the descendant. It therefore does not turn the frozen off-shell \(F,K\) obstruction into an existence result.
