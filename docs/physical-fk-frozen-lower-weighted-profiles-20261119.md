# Four lower-grade normal profiles are exact

19 November 2026. Four previously ambiguous transverse \(\operatorname{Spin}(9)\) types now have complete weighted profiles for the original metric-quotient and three-form precursor. Each contains exactly one factor of \(q^2\), for \(q=p^2\), and no factor of \(q^3\) or higher. In all four types the quadratic receives at **grade 9 from source grade 17**. The strict projection contributes no factors in these types.

| Doubled highest weight | Units | Simple | Quadratic | Cubic or higher |
|---|---:|---:|---:|---:|
| \((7,7,7,3)\) | 7 | 1 | 1 | 0 |
| \((7,7,7,1)\) | 11 | 3 | 1 | 0 |
| \((9,7,5,1)\) | 19 | 5 | 1 | 0 |
| \((12,4,2,2)\) | 30 | 1 | 1 | 0 |

The grade-15 to grade-11 simple multiplicities in the same order are **1, 2, 3, 1**. They give **787,211,264** directions on the regular PBW carrier across the four types. The remaining simple factors are the already verified grade-17 to grade-13 pivots, with multiplicities **0, 1, 2, 0**. The four grade-17 to grade-9 quadratic pivots give **369,058,816** directions on the regular carrier. Together with the independent \((8,8,6,0)\) quadratic factor from grade 19 to grade 11, this identifies **433,635,328 exact quadratic factors**. The earlier result gave only a lower bound on the number of factors of order at least two. This is not an upper bound for the untested types.

## Exactness from witnessed ranks and independent capacities

The reference operator at \(q=1\) is compiled in the same literal PBW and boost frame as the [grade-15 calibration](physical-fk-frozen-grade15-first-normal-tile-20261119.md). For each type the CUDA highest-weight projector treats both residue classes modulo four. The verifier reads the literal input, root plan, projected residues and signed matrices and checks their hashes. Every nonzero modular prefix rank comes with explicit pivot row and column lists and a nonzero determinant. The raising residuals are zero.

For each residue, write a profile as an array assigning a nonnegative number of pivots to each receiving and source grade pair. The capacity of a receiving row is its independent character multiplicity; the capacity of a source column is its character modulo the regular ordinary vector gauge. Weight regularity forbids a pivot below its source's allowed order. Each witnessed prefix lower bound is a lower bound on the sum of pivot counts in that rectangle. The already certified unit tiles and grade-13 positive row supply exact tile constraints. Finally, the sum of both residue ranks equals the independently exact nonnull multiplicity. The verifier enumerates every integral profile respecting these constraints. In each of the four types **exactly one** profile remains. This proves the stated ranks in characteristic zero without using a deficient modular rank as an upper bound. The argument does not assume that every combinatorially admissible profile is attainable.

The [sealed artifact directory](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-flat-source-all-grades-20261119/precursor-quadratic-channels/lower-weighted-profiles-20261119/) contains both residues, all device operands, the minor certificates and structural provenance. The [verifier](../scripts/fk/seal_frozen_lower_weighted_profiles.py) reproduced the seal from a fresh extraction. These types lie outside the ambient physical Euler polarization character. The result does not construct the frozen ordinary source gauge arrow or change the independent canonical 77-column calculation.

## Faster staging with exact replay

The opt-in staged runner now caches canonical triple actions and builds exterior root actions using bit-mask parity. It can share one literal reference compiler bank across both residue classes rather than recompiling the same integer operators. On the real grade-7 and grade-11 representation packets, the bit-mask construction and cache reduced the paired host preparation time from **6.34 to 2.53 seconds**. All literal exterior basis actions, duals and serialized projector plans agree exactly. This timing is for that preparation stage, not the canonical cubic production worker.

On the measured boost-minus-one literal compiler bank, caching the triple actions reduced host time from **64.99 to 8.19 seconds** with identical ordered signed integer terms. This is a matched bank-compiler timing, not a full projector or canonical-run speedup.

On all eight type/residue cases, the optimized path reproduced the literal and projected matrix archives and all **28** input, root-plan and projected-output files byte for byte. It also matched **351** selected literal scatter columns against a separate Python Clifford evaluation. The continued computation uses the RTX 4090 for the weighted projections. These checks did not restart or modify the canonical cubic run.

## Complete exponent-two and exponent-three ceiling classes

The eleven-type extension settles all of the remaining ambiguity in the 21 types whose independent structural exponent ceiling is two or three. All eleven new profiles are unique; their positive factors, where present, are simple. Across the full 21-type class, the exact regular-PBW counts are:

| Normal exponent | Exact count |
|---|---:|
| 0 | 19,945,350,400 |
| 1 | 2,987,612,672 |
| 2 | 433,635,328 |
| 3 or higher | 0 |

The [merged seal and extension operands](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-flat-source-all-grades-20261119/precursor-quadratic-channels/lower-weighted-extension-20261119/) preserve **22** residue grids, **59** GPU row packets, **594** separate literal scatter-column checks, and **213** nonzero prefix minors. This rules out cubic factors in an entire independently defined 21-type class. It does not rule out cubic or higher factors in any of the types whose independent ceiling exceeds three.
