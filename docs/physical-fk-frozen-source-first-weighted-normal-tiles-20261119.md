# First normal pivots of the full frozen source

19 November 2026. The actual frozen ordinary curvature map has **2,359,296 exponent-one pivots from source grade 31 to target grade 27** on the regular PBW module. The exponent-one tiles from grades 35 and 33 are zero. The result uses the literal frame and scale source; it is not just the normal obstruction for an arbitrary strict potential.

## Connecting the source to the strict target calculation

In the local split chart let \(\Phi=(\overline h,A_3)\) be the literal potential extraction, with the metric taken modulo its vector gradient and the three-form *not* taken modulo its gauge. Write \(\overline F=U\Phi\), where \(U\) is the identity on the metric and the strict matter curvature map on \(A_3\). The split chart identifies the matter curvature output with the three-form and gravitino gauge quotients. Subscripts zero and one indicate the constant and linear coefficients in \(q=p^2\). On the null kernel of \(\overline F_0\), the first normal term is

\[
\overline F_1=U_1\Phi_0+U_0\Phi_1.
\]

Under the [weighted normal grid](physical-fk-frozen-source-weighted-normal-rank-20261119.md), a grade \(g\) has weight \(-g-1\), so the first normal step goes to grade \(g-4\). At receiving grades 31, 29 and 27, \(\operatorname{im}\overline F_0\) fills the entire strict target \(\operatorname{im}U_0\) in that grade. This follows from the equality of the independently counted strict capacities and the previously proved literal source ranks:

| Receiving grade | Metric capacity | Literal three-form capacity | Strict flat three-form dimension | Actual curvature rank per minimal active column |
|---:|---:|---:|---:|---:|
| 31 | 45 | 36 | 36 | 11,520 |
| 29 | 729 | 669 | 441 | 244,992 |
| 27 | 5,545 | 5,844 | 2,145 | 2,366,464 |

The middle three columns are counts per active coefficient; a minimal active Clifford column has 256 such coordinates. The 441 flat directions are 432 transverse directions and nine longitudinal parameters coupled to them by the null equations. In grade 27 those equations eliminate the longitudinal and opposite-null pieces, leaving 2,145 flat directions. The strict target capacity is not the capacity of an independent gravitino target. The [verification receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-source-first-weighted-normal-tiles.json) binds the literal grade ranks, flat counts and strict normal inputs by hash.

Consequently \(U_0\Phi_1\) is removable by an actual old-source correction in each receiving grade. The connecting map is exactly the class of \(U_1\Phi_0\). In grades 35 and 33, neither quotient metric nor literal three-form has a null output. In grade 31, the [actual lower-radical frame preimage](physical-fk-frozen-null-socle-source-preimage-20261119.md#the-missing-socle-directions-become-reachable-with-lower-source-dependence) reaches all 36 top transverse flat three-form directions at zero quotient metric. The [exact first-normal GPU and minor calculation](physical-fk-frozen-strict-first-normal-active-rank-20261119.md) proves that the normal obstruction is injective on this space, even after allowing arbitrary strict potential corrections. Its dimension is \(36\cdot 65{,}536=2{,}359{,}296\) on the regular carrier, which is therefore the exact source connecting rank.

## Weighted prefix consequences

The first row of each residue grid is saturated at its unit column: rank 2,949,120 at \(\beta=-32\) and 62,717,952 at \(\beta=-30\). Each first-row prefix before that column has rank zero by weight regularity, and each later prefix has the full row rank. At \((\beta,\alpha)=(-28,-32)\), subtract the two adjacent unit ranks 605,814,784 and 2,949,120; the earlier intersection is zero. The new prefix has exact rank **611,123,200**, whose four-corner difference is the exponent-one count above. These are only the stated tiles and prefixes. The rest of the full-source Smith multiplicities and the independent target gauge lifts do not follow from this computation.
