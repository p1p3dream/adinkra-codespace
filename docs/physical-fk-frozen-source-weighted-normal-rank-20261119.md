# The full frozen normal Smith calculation reduces to constant rank profiles

19 November 2026. No sequence of increasingly thick normal-jet matrices is needed for the original ordinary curvature symbol. On a smooth mass-shell chart its Smith multiplicities are exactly the northwest rank profile of a single **constant nonnull** map with known row and column weights. The two residue sectors give ten-by-ten weight grids. This also improves the full-source exponent bound from 11 to **10**.

## Quotient the three ordinary curvature outputs without changing Smith factors

Work at \(p(q)=p_*+q n_*/2\), where \(p_*\cdot n_*=1\) and both are null. In the target use the metric, three-form and gravitino **modulo their actual ordinary gradients**, rather than their ambient curvatures:
\[
\bar F=(\overline h,\overline A_3,\overline\psi).
\]
The three ordinary curvature maps identify these quotient bundles with split submodules of the ambient curvature spaces on this chart. Their inverses use contraction with \(n_*\) (twice for the metric), since \(p(q)\cdot n_*=1\). These are operations over the normal ring, so the nonzero Smith factors of \(F\) and \(\bar F\) agree. This removes ambient rows without imposing any Euler condition or assuming those potential gauge arrows lift to the frozen source.

Take the normalized nonnull reference \(p_{\rm ref}=p_*+n_*/2\). Set \(q=\tau^4\). The normal family is the boost with \(p_*\) weight \(\tau^{-2}\), followed by momentum dilation \(\tau^2\). Use antisymmetrized PBW coefficients in the boost eigenbasis. The Clifford transport of coefficients has weight \(\tau^{-2}\) on sixteen labels and 1 on the other sixteen. Thus each PBW word of radical degree \(r\) carries exponent \(-2r\), with multiplicity \(\binom{16}{r}2^{16}\). Ordered and antisymmetrized PBW bases differ by regular triangular transformations, so this choice changes no Smith factor.

Rescale the old frame input by \(\tau^{-1}\) relative to the independent scale. The ordinary \(\overline h,\overline A_3,\overline\psi\) outputs then have explicit common dilation factors \(1,\tau^2,\tau^3\), respectively. For the three-form this uses the literal \(D^3\) and \(pD\) frame terms and \(D^2\) scale term. The strict gravitino projection adds one derivative. With the fixed transverse and \(n_*\) representatives for \(V/\langle p\rangle\), the remaining external weights are:

| Block | Exponents in \(\tau\) before PBW coefficients, with multiplicity |
|---|---|
| Frame plus scale source | \(-4:16,\ -2:144,\ 0:145,\ 2:16\) |
| Quotient metric | \(0:45,\ 2:9,\ 4:1\) |
| Quotient three-form | \(2:84,\ 4:36\) |
| Quotient gravitino | \(2:144,\ 4:160,\ 6:16\) |

Indeed the gamma-traceless frame removes the two spinor weight multiplicities from \(V\otimes\Sigma\), and the quotient vector has nine zero weights and one weight \(+2\). The dilation factors in the table are already included. Combining with PBW yields column exponents \(\alpha\) from \(-36\) to 2 and row exponents \(\beta\) from \(-32\) to 6, all even. The [weight manifest and controls](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-source-weighted-normal-rank-profile.json) specify their full regular multiplicities.

## The rank-profile calculation

Let \(C\) be the constant matrix of \(\bar F(p_{\rm ref})\) in those weight-adapted coordinates. At normal momentum the literal matrix is
\[
\bar F(q)=\operatorname{diag}(\tau^\beta)\,C\,
                    \operatorname{diag}(\tau^{-\alpha}).
\]
Each entry is a single monomial times its reference coefficient. The map is regular over \(k[q]\) in the chosen chart, so a nonzero reference coefficient requires \(\beta-\alpha\ge0\) and \(\beta-\alpha\equiv0\pmod4\). Therefore only residue sectors 0 and 2 occur.

In one sector order the rows by increasing \(\beta\) and the columns by decreasing \(\alpha\). Write \(r_{ij}\) for the constant rank on the prefix through row weight \(\beta_i\) and column weight \(\alpha_j\), with \(r_{0j}=r_{i0}=0\). The multiplicity of the profile pivot at that pair is
\[
m_{ij}=r_{ij}-r_{i-1,j}-r_{i,j-1}+r_{i-1,j-1}.
\]
It contributes \(m_{ij}\) copies of \(q^{(\beta_i-\alpha_j)/4}\) to the Smith list.

To see this, do constant elimination with earlier rows added only to later rows, and earlier columns only to later columns. The first live column in the first live row provides a pivot, and these operations clear that row and column before passing to the remaining matrix. They preserve all northwest ranks. Conjugating the operations by the two weight diagonals leaves only nonnegative powers of \(q\), because of the opposite row and column orders. Their inverses are regular as well. The resulting diagonal-scaled partial permutation therefore supplies the stated local Smith factors, up to reordering. This does not require any bound on the ranks computed at a favorable nonnull point.

The largest admissible weight difference is 40, not 42, because the weights must be congruent modulo four. Thus every finite exponent of the full ordinary frozen source is at most **10**. The same rank-profile reduction can be applied to the precursor by using the full literal \(A_3\) in place of both curled matter outputs.

## Reuse and remaining computation

There are ten row and ten column weights in each residue sector. A rank-profile pass per sector supplies the full answer, or one can combine the certified ranks of the 100 weighted prefixes in each sector. The transverse Spin(9) action commutes with these weights and the normalized reference curvature matrix, so the same calculation can be split further by transverse Cartan weight without changing the formula. Existing GPU field elimination can be used on the constant weighted blocks; exact upper witnesses are still needed wherever a structural upper bound is not saturated.

The grade-31, 33 and 35 null data are already recovered in the unit pivots: their column weights are \(-32,-34,-36\), with exact unit-rank contributions \(2,949,120,0,0\) on the regular carrier. The verifier checks these actual packet counts and compares the rank-profile formula against independent determinantal divisors on 120 small cases with repeated weights, holes and mixed residue sectors.

The [first exact normal tiles](physical-fk-frozen-source-first-weighted-normal-tiles-20261119.md) give zero exponent-one pivots from source grades 35 and 33 and **2,359,296** from grade 31. They also settle both first weighted rows and the \((-28,-32)\) prefix. The remaining weighted prefix ranks of the literal reference map have not been computed. The bound and recipe do not give a new off-shell gauge lift or alter any of the independent 77-column results. They remove the need to enumerate a succession of increasingly large normal-jet matrices for the full-source Smith problem.

The [literal grade-29 continuation](physical-fk-frozen-grade29-literal-normal-tiles-20261119.md) adds **28,901,376** exponent-one pivots at \((-26,-30)\), proves that \((-28,-36)\) and \((-26,-34)\) add no exponent-two pivots, and completes the second row in each residue sector. Lower rows remain open.

The [literal grade-27 continuation](physical-fk-frozen-grade27-literal-normal-tiles-20261119.md) adds **140,574,720** exponent-one pivots at \((-24,-28)\). The exponent-two and exponent-three tiles in that row vanish. This completes the third residue-zero row, with exact prefix ranks 13,433,307,136, 14,179,696,640, 14,185,005,056, and 14,185,005,056 at the four allowable columns.

The [literal grade-25 continuation](physical-fk-frozen-grade25-literal-source-20261119.md) gives an exact projected first-normal rank **322,961,408** at \((-22,-26)\), hence that lower bound on the actual tile. Equality and the other third-row residue-two ranks await the ordinary grade-21 receiver check.

The [complete null-flat source image](physical-fk-frozen-complete-null-flat-source-image-20261119.md) now splits the full ordinary normal cokernel as a central module. Its positive Smith multiset is the literal precursor's positive multiset plus **757,202,944** simple factors. This solves the strict projection's contribution independently of the lower exact weighted receiver ranks.

The [exact grade-21 receiver](physical-fk-frozen-grade21-normal-tiles-20261119.md) reaches all 124 sector ceilings. It fixes the third residue-two row: the sole positive tile is **322,961,408** simple factors from grade 25, and the exponent-two and exponent-three tiles vanish.

The [first forced quadratic normal channel](physical-fk-frozen-quadratic-normal-channels-20261119.md) rules out a simple-factor-only classification of the full frozen source. The doubled \((8,8,6,0)\) multiplicity space has exactly three units and one \(q^2\) factor. Restoring the representation and active columns gives **64,576,512** quadratic factors from the literal precursor, not the strict matter projection.

The [full grade-19 receiver](physical-fk-frozen-grade19-normal-tiles-20261119.md) is now exact. Its first-normal tile from grade 23 has rank **262,406,144**, and the order-two through order-four tiles at that receiver vanish. This closes the fourth residue-zero row.

The [full grade-17 receiver](physical-fk-frozen-grade17-normal-tiles-20261119.md) closes the fourth residue-two row. Its unit rank is **124,850,798,592** on the regular PBW carrier, and every positive-order tile into this grade vanishes. At the next lower receiving grade, 15 in residue zero, the independent character already excludes full literal saturation.
