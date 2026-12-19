# Grade 21 is saturated and the third residue-two row is exact

19 November 2026. All **124** independent Spin(9) highest-weight sectors of the frozen grade-21 literal precursor reach their row ceilings. The actual ordinary rank is **143,403,008** on one minimal active column and **36,711,170,048** on the regular PBW carrier. It follows that the grade-25 to grade-21 first-normal tile has exact rank **322,961,408**, and the other positive-order tiles in its receiving row vanish.

## Actual receiving image

The rank calculation retains the metric quotient and uncurled three-form with the original literal frame operators in all four boost packets. On the reduced shell the target has no strict flat matter in grade 21: the first possible flat exterior degree is 12, whereas this grade's longitudinal two-form has exterior degree 11. Thus full literal rank also fills the ordinary strict receiving image. Although the rank tests use only frame columns, no independent scale can increase rank beyond the filled target. In fact the known vector arrow removes a scale leg locally while preserving both readouts: use parameter \(11n\Psi\) on the chart \(p\cdot n=1\), where its scale component is \(p\cdot\Xi/11\).

Stonkbot processed 18 pilot sectors, followed by the original continuation and a compact GPU-resident tail. The accelerated tail projects and solves in one context, verifies all simple-root residuals, and gives the exact rank 24 in the final zero-weight sector. The [union of verified rank records](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g21-literal-normal-tiles-20261119/grade21-sealed.json) authenticates the three GPU passes and checks all 124 distinct target types. Full character capacity at a good prime certifies the same rank in characteristic zero. Input and plan digests are retained in the per-sector reports; the deterministic staging replay is `scripts/fk/stage_frozen_literal_highest.py --grade 21`.

For the literal null cokernel, let \(J\) be the exterior radical ideal. Right multiplication by \(J\) raises the exterior grade index \(r=(g+1)/2\) by one. The target starts at \(r=-2\), and grade-21 saturation and its higher-grade consequences leave no cokernel at \(r\ge11\), so \(J^{13}\) annihilates the cokernel. At grade 15 all target packets have exterior degree at least eight and the [character bound](physical-fk-frozen-precursor-normal-rank-floor-20261119.md) proves a nonzero cokernel there. Thus its eighth radical power is still nonzero. This bounds the null literal cokernel's radical nilpotence index between nine and thirteen.

## Exact normal row

The strict target projection is \(U\) and the literal precursor is \(\Phi\), so \(F=U\Phi\). On the reduced kernel of the source the first-normal term is \(U_1\Phi_0+U_0\Phi_1\). Grade-21 surjectivity onto the strict image lets the actual source cancel the second term. The strict first-normal obstruction is injective on the complete grade-25 reachable null-flat space. That space has the independently verified dimension **322,961,408**, so the previous projected lower bound is now an equality for the unprojected tile as well.

For a grade-29 input that survives its first normal step, strict first-normal injectivity forces its reduced precursor to vanish. Use grade-25 precursor surjectivity to cancel its next precursor coefficient, then use the grade-21 ordinary receiving image to cancel the second-order residual. This gives zero exponent-two pivots from grade 29. A grade-33 input begins with zero precursor. Successive literal corrections at grades 29 and 25, followed by an ordinary correction at grade 21, eliminate the third-order residual as well.

| Third residue-two row, \(\beta=-22\) | Exact northwest prefix rank |
|---|---:|
| \(\alpha=-22\) | 36,711,170,048 |
| \(\alpha=-26\) | 40,524,840,960 |
| \(\alpha=-30\) | 40,616,460,288 |
| \(\alpha=-34\) | 40,616,460,288 |

Earlier prefixes vanish by weight regularity. The [row seal](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g21-literal-normal-tiles-20261119/sealed.json) binds the receiving rank, the grade-25 precursor and the preceding exact row. This closes this weighted row, not the full normal profile or the off-shell target gauge construction.
