# At least 100 billion nonunit normal factors in the frozen ordinary map

19 November 2026. The unchanged ordinary source has at least **100,282,749,696 positive normal Smith factors** on the regular PBW carrier, counting every exponent \(e\ge1\) once. At least **99,525,546,752** already arise in the literal metric-plus-three-form extraction. Exactly 757,202,944 simple factors are added by the strict matter projection. The bound counts modes over the central normal ring, not physical polarizations or the number of independent component gauges.

## Count the unit pivots before the strict projection

At a nonzero null momentum, let \(E_r=\Lambda^r S\) for the 16-dimensional transverse spinor, with exterior powers outside 0 through 16 zero. Let \(V\) be the 9-dimensional transverse vector. At source grade \(2r-1\), the source and its ordinary vector gauge parameter have the following characters before multiplying by the 256-dimensional minimal active Clifford module:
\[
\begin{aligned}
A_r&=S\otimes E_{r+1}\oplus(V\otimes S\oplus 1)\otimes E_r
        \oplus(V\otimes S)\otimes E_{r-1}\oplus S\otimes E_{r-2},\\
K_r&=E_r\oplus V\otimes E_{r-1}\oplus E_{r-2}.
\end{aligned}
\]
The four terms in the source are the literal frame boost packets, with the independent scale in the second term. The known vector arrow is injective at nonzero momentum and vanishes in the literal precursor with the metric quotiented by its gradient. The same packet formula reproduces the [independent gauge dimensions at grade 23](physical-fk-frozen-null-full-source-grade23-20261119.md), grade 25 and grade 27.

For the metric quotient and *uncurled* three-form, the target character is
\[
B_r=(\operatorname{Sym}^2 V\oplus\Lambda^2 V)\otimes E_r
\oplus(\Lambda^3V\oplus V\oplus V)\otimes E_{r+1}
\oplus(\Lambda^2 V\oplus1)\otimes E_{r+2}.
\]
The last two terms keep the two transverse-vector contributions and the two-null metric row, with no Euler constraints. These dimensions exhaust the full source, all eleven ordinary vector gauge components, and the 220 literal target components with the stated shifts.

The rank of the reduced precursor in each Spin(9) type is at most the smaller multiplicity in its source modulo \(K_r\) and its target. The [whole-grade character receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-flat-source-all-grades-20261119/positive-normal-rank-floor.json) checks both the exterior dimensions and the Weyl dimensions of every irreducible summand. The resulting ceilings are **824,699,759,872** with the representation restrictions and **826,294,927,360** without them, on the regular PBW module. The character restrictions improve the resulting factor lower bound by 1,595,167,488. They are upper bounds on the null image, not substitutions for the literal rank solves.

## Subtract from the exact nonnull rank

The [exact nonnull rank](physical-fk-frozen-timelike-metric-rank-20261119.md#exact-characteristic-zero-result) of the precursor and ordinary map is **924,225,306,624**. Since reduction modulo \(q=p^2\) counts the unit pivots, the difference gives at least **99,525,546,752** positive factors in the precursor. The [normal cokernel splitting](physical-fk-frozen-complete-null-flat-source-image-20261119.md#the-strict-normal-factors-split-off-as-central-modules) adds the strict summand directly, giving the stated ordinary lower bound. This avoids attributing the much larger precursor defect to a failed strict matter lift. The exact distribution of precursor exponents remains open.

The character cap also proves that the grade-13 and grade-15 literal targets cannot be filled at null momentum, even though their total source dimensions would suffice. Grade 15 misses at least **46,332** rows on one minimal active column, or **11,860,992** on the regular carrier. Grade 17 is the first grade not ruled out by the same test. Since the precursor commutes with right exterior multiplication on the null algebra, a full literal grade-17 solve would also fill every higher grade. A lower-bound rank test at grade 17 is not sufficient for this implication.
