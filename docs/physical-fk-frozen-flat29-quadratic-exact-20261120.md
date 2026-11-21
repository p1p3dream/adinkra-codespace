# The quadratic PBW29 strict-flat target lifts in characteristic zero

The unchanged frozen source reaches the entire **128,128-dimensional** quadratic pure-PBW29 strict-flat three-form target on the reduced polynomial null shell. A source of momentum degree three attains the image; degree two does not. The literal quotient metric is zero, so the lift has zero ordinary Riemann. It supplies no independent off-shell \(K\).

## Exact source and verification

The [target classification](physical-fk-frozen-flat29-quadratic-target-20261120.md) identifies a single irreducible Spin(11) summand of doubled highest weight \((5,5,5,1,1)\). It has one normalized highest seed and no pure target at momentum degree zero or one. The earlier [degree-two obstruction](physical-fk-frozen-flat29-quadratic-target-20261120.md#exact-exclusion-through-source-momentum-degree-two) is in characteristic zero: ordinary vector gauges give the coefficient-rank ceiling 186, and a literal augmented minor attains 187. The source-degree-three result is therefore minimal in the frozen comparison.

The reconstructed source with denominator of 3,238 bits passes direct substitution over \(\mathbf Q(i)\), not only residue checks:

| Check | Rows | Nonzero residuals |
|---|---:|---:|
| Degree-three signed frame roots | 1,027,712 | 0 |
| Degree-three signed scale roots | 418 | 0 |
| Literal three-form rows in operator support | 207,784 | 0 |
| Literal metric quotient rows in operator support | 71,759 | 0 |
| Remaining literal rows, covered by the degree bound | 230,421 | 0 |

The earlier exact source coefficients are also independently reconstructed and checked. The literal verifier regenerates the route bytes and checks the three-form labels and prescribed seed independently. It reconstructs the signed operator entries, not the large source residuals, with a 63-bit CRT product exceeding twice the certified entry bound. The final contraction uses the exact source integers and has no modular reduction. The denominator and largest cleared source numerator use 3,238 and 3,248 bits respectively. The original \(509,964\)-row layout is accounted for; the only nonzero prescribed three-form seed coefficient is matched.

## Global on-shell scope

The signed root tests verify the covariant anchor maps into the frozen frame and scale. The [cyclic presentation](physical-fk-frozen-six-physical-anchor-packets-20261119.md#evaluation-at-opposite-weights) supplies the homogeneous harmonic momentum factors. Both the actual operator and the classified target are covariant, so equality on their common cyclic tensor is a polynomial identity on \(q=p^2=0\), not a momentum-dependent choice of unrelated fibre lifts. Covariance carries the nonzero normalized highest image to the full irreducible target. The prescribed three-form is strict flat by its classification, and the ordinary metric quotient vanishes in the literal check.

Together with the [PBW30](physical-fk-frozen-flat30-quadratic-complete-exact-20261120.md) and [PBW31](physical-fk-frozen-flat31-quadratic-target-20261119.md) calculations, these three pure exterior degrees supply **163,141 independent quadratic flat three-form directions**. This is not a classification of lower exterior degrees or of mixed-grade targets.

The [strict normal theorem](physical-fk-frozen-strict-normal-elementary-divisors-20261119.md#exact-smith-counts-and-all-normal-thickenings) still rules out any curvature-flat continuation modulo \(q^2\) with this nonzero reduced matter value. Multiplying a representative by \(q^{n-1}\) gives a last-layer shift modulo \(q^n\), but its reduction is zero when \(n>1\). The calculation therefore closes a reduced-shell image question without repairing the missing regular gauge arrow, changing the strict descendant, or deciding the canonical cubic 77-column calculation.

[Exact source and signed receipts](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat29-quadratic-target-20261120/degree3-exact/).
