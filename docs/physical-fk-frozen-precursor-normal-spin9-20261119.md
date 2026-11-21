# Spin(9) resolves a new simple normal factor of the frozen source

19 November 2026. Of the **156** transverse Spin(9) types in the exact nonnull literal image, at least **144** lose rank at the smooth null shell. The weight calculation forces a simple \(q=p^2\) factor from the literal source itself, independently of the strict matter projection. Its doubled highest weight is \((9,7,7,1)\), with dimension **672,672**. It contributes at least **172,204,032** additional simple factors on the regular PBW carrier. The full ordinary map now has at least **929,406,976** simple factors, including the previously isolated strict matter summand.

## Transport the exact timelike character, not just its rank

The exact nonnull image character was computed on one 65,536-dimensional simple Clifford module. Under the transverse \(\operatorname{Spin}(9)\) the two 16-generator Clifford factors are the active directions and the directions that become radical on the null shell. Over the normal fraction field a single simple left active column retains the **regular** radical Clifford factor, \(\operatorname{End}(W)\). Thus its image character is the restriction of the exact timelike image to Spin(9), tensored with \(W^*\). The 256-dimensional radical spinor has the same transverse character as the active Clifford spinor, because the two spaces of generators carry equivalent 16-dimensional Spin(9) actions. This twist is necessary: the timelike simple Clifford module is not the same carrier as one active column on the smooth normal chart.

The calculation restricts every timelike highest weight by the multiplicity-free interlacing rule and checks its Weyl dimension. It then multiplies by the radical spinor character using the Weyl alternant. The resulting exact generic multiplicities account for the full regular rank **924,225,306,624** after the other 256 active columns are restored.

## Unit caps and exponent caps

At each grade, the null unit rank of a Spin(9) type is bounded by the smaller target multiplicity and source multiplicity modulo the known vector gauge. This gives a bound for each type separately. At nonzero normal order, a rank-profile pivot can only pair a column and row whose weights satisfy \(\beta-\alpha\in4\mathbb Z_{\ge0}\). The largest such gap allowed by the literal source and target characters gives a separate exponent ceiling for every type.

Six types have maximum exponent one. For doubled weight \((9,7,7,1)\), the exact generic multiplicity is two, the unit multiplicity is at most one, and the weight gap allows no exponent above one. Hence at least one simple factor is forced in its multiplicity space. Multiplication by its dimension and 256 gives 172,204,032, without assuming that every null unit row reaches its cap. The [type certificate](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-flat-source-all-grades-20261119/precursor-normal-spin9-torsion-bounds.json) records the generic multiplicities, null upper bounds and exponent ceilings. It does not determine every positive exponent, and it does not construct an off-shell gauge arrow.

## Exact GPU closure of the six types

The 4090 reached the source-and-target unit cap in every contributing grade for all six types. There are 11 literal rank probes across grades 13, 15 and 17. They supply exact unit multiplicities even in the grade-13 block with three target copies but only one source copy. The exact strict flat character has zero multiplicity in each of these six types. Their Smith lists for the ordinary map are therefore the same as for the literal precursor.

| Doubled highest weight | Unit factors per multiplicity space | Simple \(q\) factors |
|---|---:|---:|
| \((9,7,7,1)\) | 1 | 1 |
| \((11,5,5,3)\) | 1 | 0 |
| \((13,3,3,3)\) | 1 | 0 |
| \((14,0,0,0)\) | 3 | 0 |
| \((14,2,2,2)\) | 3 | 0 |
| \((15,1,1,1)\) | 2 | 0 |

Thus the forced contribution from \((9,7,7,1)\) is exactly **172,204,032** simple factors, not merely a lower bound in that type. The other five tested types have no positive factors. The ordinary lower bound of **929,406,976** simple factors remains a lower bound for the full source because other types have not been classified. The [six-type seal and replay inputs](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-flat-source-all-grades-20261119/precursor-six-simple-channels/) preserve every residue matrix, root plan and rank receipt.
