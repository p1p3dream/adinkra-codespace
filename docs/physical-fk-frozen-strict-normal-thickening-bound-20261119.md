# Frozen matter gauges cannot persist through the eleventh normal thickening

19 November 2026. This is a **normal-to-the-mass-shell** bound, distinct from the momentum-vertex bound. A strict three-form potential that is curvature-flat modulo \((p^2)^{11}\) on a smooth nonzero-momentum chart has zero literal three-form and derived gravitino potential on the reduced shell. In particular the nonzero three-form gauge image used in the fixed-null split cannot be the restriction of curvature-flat strict gauges on that thickening.

## The strict map being bounded

Write \(q=p^2\). Keep the exact linear relation \(\psi=\psi(A_3)\) given by the homogeneous, order-one Clifford projection of \(C^{-1}D A_3\), with no independent gravitino connection. On regular PBW coefficients let
\[
L_p:A_3\longmapsto\bigl(p\wedge A_3,\ p\wedge\psi(A_3)\bigr).
\]
The [timelike Casimir certificate](physical-fk-frozen-ordinary-kernel-factorization-20261119.md) proves that \(L_p\) is injective at one normalized nonnull momentum, on the full regular Clifford carrier. Covariance, a constant nonzero dilation, and scalar extension give the same result at the reference \(p_{\rm ref}=p_*+n_*/2\), with \(p_*^2=n_*^2=0\), \(p_*\cdot n_*=1\), and \(p_{\rm ref}^2=1\). Thus \(L_{\rm ref}\) has a coefficient-linear left inverse. The purpose here is to bound its transport, not to estimate determinants of the full regular PBW matrix.

## Controlled transport from the nonnull reference

First take the normal family \(p(q)=p_*+q n_*/2\). With \(q=\tau^4\), \(t=\tau^2\), this is the Lorentz boost \(b(t^{-1})\) of \(p_{\rm ref}\) followed by a uniform momentum dilation by \(t\). The boost weights on vectors are \(\tau^{-2},1,\tau^{2}\), with each nonzero extreme occurring once, and the spinor weights are \(\tau^{-1},\tau\) with multiplicities 16 and 16. For the Clifford algebra **transport of coefficients**, the dilation sends old generators to \(\tau^{-1}\) times the new generators: the new anticommutator is multiplied by \(t\). Combined with the boost, the transported generator exponents are therefore \(-2\) and 0, each on 16 labels. In the antisymmetrized PBW basis the coefficient transport has a pole in \(\tau\) of order at most 32. Its inverse has no PBW poles. Returning to ordered PBW adds none because the basis changes are polynomial at each momentum.

Let \(T_A,T_G,T_R\) denote these coefficient transports with the corresponding exterior and spinor factors. The strict definition of the curls gives
\[
L_{p(q)}T_A
 =\operatorname{diag}(\tau^2 T_G,\ \tau^3 T_R)\, L_{\rm ref}.
\]
The two factors are different: the ordinary four-form has one explicit momentum, while the Rarita curl has one momentum and one derivative of \(A_3\). The pole count for the inverse is:

| Factor | Maximum pole in \(\tau\) |
|---|---:|
| \(T_A\): PBW and exterior three-form | \(32+2=34\) |
| Inverse four-form transport and its explicit rescaling | \(0+2+2=4\) |
| Inverse spinor two-form transport and its explicit rescaling | \(0+2+1+3=6\) |

Every exterior power of the vector boost has at most one \(\tau^{-2}\) factor, as its pole subspace has rank one. Transporting the reference left inverse therefore costs at most \(\tau^{-40}\). Average the transported left inverse over \(\tau\mapsto i^j\tau\), \(0\le j<4\), to descend to \(q\); the map being inverted is already invariant. This gives a left inverse with pole at most \(q^{-10}\).

To pass to a full nonzero-momentum chart, set \(a=p\cdot n_*\) with \(a\) a unit and use \(b(a)\) followed by the null shear fixing \(n_*\), exactly as in the [chart transport](physical-fk-frozen-null-refined-lift-bound-20261119.md). They send \(p_*+q n_*/2\) to \(a p_*+v+(q-v^2)n_*/(2a)\). These factors involve only the chart unit, not inverse powers of \(q\). If a spin lift uses a square root of \(a\), a further deck average descends the left inverse. Multiplying by \(q^{10}\) yields a regular chart matrix \(B\) with
\[
B L_p=q^{10}I .
\]
The [normal-transport receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-strict-normal-thickening-bound.json) binds the nonnull injectivity proof, checks the Clifford boost and shear identities, and records the pole bound for each exterior degree. It is a pole bound on a left inverse, not a computed Smith list.

## What survives thickening

Over the chart quotient by \(q^n\), flatness gives \(q^{10}A_3=0\), so for \(n>10\)
\[
A_3\in q^{n-10}\mathcal A/(q^n),\qquad
\psi(A_3)\in q^{n-10}\mathcal A/(q^n).
\]
Here \(\mathcal A\) is the regular PBW module, free over the central base, and \(q\) is a nonzerodivisor before truncation. Thus no nonzero literal matter potential in a flat strict null mode prolongs as a flat potential through order 11. A globally polynomial frozen source shift satisfying ordinary \(F K=0\) modulo \(q^{11}\) has zero matter potential modulo \(q\): the statement holds on the nonzero charts and hence coefficientwise on the irreducible reduced null cone.

This rules out prolonging the [nonzero 6,400-dimensional matter image](physical-fk-frozen-null-equivariant-split-20261119.md) to a strict curvature-preserving gauge equivalence on that normal thickening. It does not rule out those gauges on the exact shell, determine which of the intermediate thicknesses they reach, bound the whole frozen source cokernel, or change the ordinary metric gauge arrow. A construction with independent auxiliaries and a changed descendant is outside the strict map bounded here.

The [first-normal separation](physical-fk-frozen-strict-first-normal-obstruction-20261119.md) explicitly finds strict top transverse gauges that already fail modulo \(q^2\). Its ordered output gives the full \(129\times36\) first-obstruction operator over the active Clifford algebra for that top exterior sector.

The [complete first-normal rank](physical-fk-frozen-strict-first-normal-active-rank-20261119.md) shows that the operator is injective on the entire top transverse sector. This sharpens the obstruction for the actual 6,400-dimensional split image from failure by order 11 to failure already modulo \(q^2\).

The [right-module propagation argument](physical-fk-frozen-strict-normal-elementary-divisors-20261119.md) removes the restriction to the top sector. In the strict matter potential map all normal elementary divisors are simple, and its flat kernel modulo \(q^n\) is exactly the reduced kernel placed in the last normal layer.
