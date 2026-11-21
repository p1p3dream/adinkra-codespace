# Complete literal grade-25 frozen source image

19 November 2026. At the pinned nonzero null momentum, all **82** independent Spin(9) highest-weight sectors of the unchanged frozen source attain their literal metric-plus-three-form ceilings. This is a calculation before taking either matter curl. At grade 25 the original source reaches every strict null-flat three-form shift at fixed quotient metric. Neither hook is imposed.

## Exact rank

There are 26,296 quotient metric coordinates and 31,896 literal three-form coordinates per active coefficient. The GPU solve keeps both opposite-null metric packets and all four literal three-form packets. It uses the actual \(H_{-3},H_{-1},H_{+1},H_{+3}\) source operators, not an abstract target ansatz. Additional scale columns cannot increase rank beyond the attained row ceiling.

Each source sample is expanded into actual Clifford residues. The RTX 4090 applies the sparse Spin(9) extremal projector, verifies all simple-raising residuals, and eliminates the projected sample matrix over \(\mathbb F_{257}\). The largest highest-weight multiplicity is 133. A separate ordinary CPU projector and FLINT rank solve on a 406-by-384 input with 46 root transitions matches the projected GPU bytes and rank 15. Full row multiplicity at every highest weight makes every lower bound exact in characteristic zero.

| Grade-25 quantity | One minimal active column | Regular PBW carrier |
|---|---:|---:|
| Literal precursor rank | 14,897,152 | 3,813,670,912 |
| Ordinary curvature rank | 13,635,584 | 3,490,709,504 |
| Reachable strict null-flat matter at fixed metric | **1,261,568** | **322,961,408** |

The middle row is the [independent exact ordinary calculation](physical-fk-frozen-null-full-source-grade25-20261119.md). The difference is all 4,928 strict null-flat matter directions per active coefficient. The [seal](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g25-literal-source-20261119/sealed.json) checks the dimensions, ranks, input hashes and top-weight support. The [replay archive](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g25-literal-source-20261119/replay-inputs.tar.zst) preserves every raw residue matrix and root plan.

## First normal consequence and the receiving gate

Write the actual ordinary source curvature as \(F=U\Phi\) for the literal precursor \(\Phi\) and the strict target projection \(U\). On the source null kernel the first-normal term is \(U_1\Phi_0+U_0\Phi_1\). Project its grade-21 receiving class further to \(\operatorname{coker}U_0\). The second term then vanishes irrespective of the old-source rank at grade 21. The [strict first-normal obstruction](physical-fk-frozen-strict-normal-elementary-divisors-20261119.md) is injective on reduced flat matter, so this projected connecting map has exact rank **322,961,408**.

It follows that the actual grade-25 to grade-21 connecting rank is **at least** that large. Alongside the three previous grades this proves at least **494,796,800** exponent-one pivots for the full frozen ordinary map. To identify the unprojected rank with this bound, the degree-21 source must fill its receiving strict target. That target has no null-flat literal matter and its independent ceiling is 143,403,008 on one minimal active column. The grade-21 solve tests the entire literal precursor directly. Neither saturation there nor the higher normal tiles in that row are asserted here.

The [normal bound receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g25-literal-source-20261119/normal-tile-lower-bound.json) keeps the exact projected rank separate from the unknown receiving rank.

These results concern local normal rank and actual null values of gauge shifts. They do not yield a regular off-shell gauge arrow \(K\).
