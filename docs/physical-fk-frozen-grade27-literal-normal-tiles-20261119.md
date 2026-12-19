# Literal grade-27 source image and the third normal rank row

19 November 2026. At the pinned nonzero null momentum, the unchanged frozen frame-plus-scale source reaches the entire literal grade-27 three-form at fixed quotient metric. This gives **140,574,720** exact first-normal pivots from grade 27 to grade 23 and completes the third row of the residue-zero rank grid. Neither hook is imposed. No independent regular off-shell matter gauge arrow follows from this result.

## Literal image before either matter curl

The metric quotient has 5,400 transverse rows, 144 opposite-null/transverse rows and one opposite-null square row per active coefficient. The literal three-form has 36 opposite-null two-form rows at exterior degree 16, 1,488 transverse and double-null rows at degree 15, and 4,320 longitudinal two-form rows at degree 14. The latter are retained before the Rarita projection, not replaced with its 2,175 independent curvature rows.

The earlier triangular metric calculation selects the 145 opposite-null metric rows first. The two positive-boost source packets in the new solve cannot change these rows. The \(H_{+1}\) packet supplies transverse metric and opposite-null three-form rows; \(H_{+3}\) preserves the metric quotient. The solve retains both complete matter packets and the metric head together, so a full row result fills the literal matter while holding the entire quotient metric fixed.

All **61** independent Spin(9) Cartan sectors attained their independently counted row ceilings over \(\mathbb F_{257}\) on the RTX 4090. The largest matrix had **16,208 rows and 41,872 columns** and reached rank 16,208. Sparse residue assembly was checked against ordered Clifford multiplication and raw Cartan eigenvalues on sampled columns. A separate FLINT replay of a 1,593-by-6,686 sector agrees, and duplicating one row drops the rank to 1,592 on both devices. The Weyl-weight count exhausts 2,878,464 rows before adding the 145 metric rows per active coefficient. Each modular full row rank is an exact characteristic-zero result because the corresponding row count is an upper bound.

GPU elimination took **14.93 seconds** of summed device time across the 61 sectors, excluding host staging, transfer and launch overhead. The sparse stream held 83.2 MB of residues instead of 4.35 GB of dense input, before compression.

The resulting precursor rank is **2,915,584** on one minimal active column and **746,389,504** on the regular PBW carrier. Subtracting the [exact grade-27 ordinary curvature rank](physical-fk-frozen-null-full-source-grade27-20261119.md) leaves all **2,145** null-flat matter directions per active coefficient reachable by actual frozen field variations at zero quotient metric. The [rank and input seal](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g27-literal-normal-tiles-20261119/sealed.json) binds the GPU replay and earlier rank operands. The [replay archive](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g27-literal-normal-tiles-20261119/replay-matrices-and-ranks.tar.zst) contains all 61 matrices and the duplicated-row control.

## First-normal pivot and the two higher-order zeros

Factor the ordinary curvature map as \(F=U\Phi\), with \(\Phi=(\overline h,A_3)\) the literal precursor and \(U\) the strict curvature projection. At receiving grade 23, the [full frozen ordinary rank](physical-fk-frozen-null-full-source-grade23-20261119.md) equals the independent strict target capacity:
\[
(87{,}060+121{,}920-4{,}004)\cdot256=52{,}473{,}856.
\]
Therefore \(U_0\Phi_1\) is removable by a grade-23 old-source correction. The [strict first-normal obstruction](physical-fk-frozen-strict-normal-elementary-divisors-20261119.md) is injective on all strict null-flat matter modulo the strict receiving image. Applying it to the now exact literal grade-27 preimage gives a connecting rank of \(2{,}145\cdot65{,}536=140{,}574{,}720\).

For a grade-31 vector surviving the first normal step, its reduced precursor is flat, and the strict first-normal obstruction forces that precursor to vanish. Grade-27 precursor surjectivity then allows a first-order correction cancelling the entire first precursor coefficient. The second curvature coefficient belongs to the strict grade-23 image, which the old source fills. Thus the exponent-two tile from grade 31 is zero.

A grade-35 input starts with zero literal precursor. Successive source corrections in grades 31 and 27 kill the first and second literal precursor coefficients, respectively. The third curvature coefficient again lies in the strict grade-23 image and is cancelled by an actual old-source correction there. Thus the exponent-three tile from grade 35 is zero.

| Third residue-zero row, \(\beta=-24\) | Exact northwest prefix rank |
|---|---:|
| \(\alpha=-24\) | 13,433,307,136 |
| \(\alpha=-28\) | 14,179,696,640 |
| \(\alpha=-32\) | 14,185,005,056 |
| \(\alpha=-36\) | 14,185,005,056 |

Earlier prefixes of this row vanish by weight regularity. Together with grades 31 and 29, the three exact first-normal tiles account for **171,835,392** exponent-one pivots of the full frozen ordinary map. Lower rows of the [weighted profile](physical-fk-frozen-source-weighted-normal-rank-20261119.md) still need their own certificates, as do the regular off-shell gauge arrows and the decisive physical 77-column test.
