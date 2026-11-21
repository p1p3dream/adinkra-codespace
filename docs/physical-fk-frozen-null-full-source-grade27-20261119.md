# Exact ordinary curvature rank of the frozen grade-27 null source

19 November 2026. This continues the [full frozen grade-29 calculation](physical-fk-frozen-null-full-source-grade29-20261119.md) at the same pinned nonzero null momentum, using one minimal active Clifford column of dimension 256. Neither hook is imposed. Grade 27 is now closed at exact ordinary curvature rank **2,366,464**. The intermediate bounds below document how the complete source rank was certified. This is a null-fibre result, not a new cutoff for the frozen program.

## Curvature rows and exact metric rank

The ordinary metric has independent packets $n^2$ at radical degree 16, $n$-transverse at 15, and transverse symmetric at 14. Their exact formal ranks with the appropriate one-radical input derivatives are 1, 144 and 5,400. Choosing them in that order gives the previously certified total metric curvature rank $5,545\cdot256=1,419,520$.

The grade permits literal three-form packets $n\wedge C'_{16}$, $T_{15}$, $p\wedge n\wedge b_{15}$ and $p\wedge C_{14}$. Ordinary four-form flatness sets $C'_{16}=T_{15}=0$. On that subspace, the [exact flat-matter equations](physical-fk-frozen-null-flat-matter-kernel-20261119.md#exact-reduction-at-every-radical-degree) require $b_{15}=0$ and $\delta_{14}C_{14}=0$. Here $U=\delta_{14}C_{14}$ has rank 2,175 in the target before active multiplication. Thus the independent matter row ceiling is $36+1,344+144+2,175=3,699$ per active coefficient.

## All 1,524 algebraic matter row directions are reached

The [radical-packet test](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g27-matter-radical-packets.json) keeps the literal metric and both of these source packets:
- $H_{+1}$ with radical degree 13 gives rank 5,436 on the 5,400 transverse metric and 36 top $n\wedge C'$ rows together. The metric-only rank is 5,400. Thus all 36 new matter rows can be varied without changing any metric curvature. This packet cannot change either of the two other independent metric weights.
- $H_{+3}$ with radical degree 12 has only a metric gradient. On its three-radical terms the pair $(T_{15},b_{15})$ has exact formal rank 1,472 of 1,488. Sixteen independent integer left-kernel vectors, one in each XOR sector, close the upper bound. These terms have no active derivative, so the same deficiency occurs on each active coefficient.

The deficit is resolved by allowing $H_{+1}$ to contribute its actual two-radical, one-active part. The [deficit-fill replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g27-deficit-fill-formal.json) reconstructs all sixteen literal high-frame left annihilators, and computes the $H_{+1}$ response in precisely those rows. At fixed transverse metric and top $n\wedge C'$ it reaches all **256 independent formal derivative-labelled entries** in this deficit, verified at both primes. Choosing only one invertible active derivative therefore fills all sixteen actual missing directions per active coefficient. The high frame then corrects the other 1,472, still preserving the metric and top $n\wedge C'$.

It follows that the source is onto all $36+1,488=1,524$ rows of these three packets at fixed ordinary metric curvature. This does not yet prove full rank of the fourth packet, $U$.

## A lower bound for the last closed-Rarita packet at fixed preceding rows

The high frame also gives a certified additional rank with $T=b=0$, hence at fixed metric, $C'$, $T$ and $b$. Use a projection of $U$ onto four target omitted radical labels, with all their 576 transverse spinor-form coordinates. The [single-derivative family replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g27-closed-matter-direction-union-4.json) retains all $T,b$ rows and all 16 formal derivative labels of this $U$ projection.

For each active derivative $d$, restrict the formal left nullspace to its $d$ output slice. The orthogonal complement is exactly the possible $U$ vectors when all other selected derivative slices, $T$ and $b$ are zero. Since $q_d^2=1$, each such vector times an arbitrary active Fock coefficient is in the actual $U$ image. Taking the span across all 16 such families gives **448 independent geometric directions** at each of the two primes, hence at least $448\cdot256=114,688$ actual rows at fixed preceding packets. This is a modular lower-bound proof on the original linear operator, not an assumption that finite-field kernel vectors lift one by one to rational vectors.

Combining the independently adjustable packets gives
$$
1{,}924{,}352\ \leq\ \operatorname{rank}F_{\rm ord}^{(27)}\
\leq\ 2{,}366{,}464.
$$
The upper bound is the full known target rank on this grade. The untested part is the actual grade-27 $U$ image at fixed metric, $C'$, $T$ and $b$, not the preceding three matter packets or the metric. None of this supplies an independent off-shell matter gauge arrow.

The same span calculation now covers a projection onto [eight omitted radical labels](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g27-closed-matter-direction-union-8.json). It independently yields **816** geometric directions at both primes, giving $208,896$ actual additional rows at fixed preceding packets. This supersedes the four-label lower bound. The [combined rank receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-grade27-ordinary-rank-bounds.json) gives the improved interval
$$
2{,}018{,}560\ \leq\ \operatorname{rank}F_{\rm ord}^{(27)}\
\leq\ 2{,}366{,}464.
$$

## Full target labels and all Cartan sectors

The eight-label projection was superseded first by the [full-label four-mode Clifford subcube](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g27-closed-matter-subcube4-full.json). With all sixteen output labels kept, the single-derivative restriction alone has zero rank. Taking complete pairs of derivatives belonging to the same four active modes instead gives an exact rank of 30,676 on each of sixteen Fock subcubes. The complementary occupations only change signs, and the checked diagonal identifications give an actual additional rank of 490,816. This independently verifies a lower bound without assuming that the independent active derivative slices survive common Clifford action.

The complete [Cartan computation](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g27-Cartan-H3-all45-mod257.json) supersedes that restriction. The Fock weights come from the literal Spin(9) Cartan actions on the original active column. The target-supported weight spaces form 45 Weyl orbits. On the first sixteen sectors, the residue assembly was independently replayed on the raw target and matched the compiled assembly byte for byte. The first twenty compact matrices also matched independent finite-field CPU ranks. The 4090 tested all 45 sectors modulo 257, including weight zero, which also matched an independent FLINT solve and a separate solve modulo 509.

Summing using the Weyl orbit sizes, the high-frame joint map to $(T,b,U)$ has rank at least 931,072 of the 933,632 target ceiling. The exact rank of its $(T,b)$ projection is 376,832, so its $U$ image at $T=b=0$ has rank at least 554,240. The high frame preserves metric curvature and $C'$ throughout. Adding the already independent metric and preceding algebraic matter packets gives the current full-source interval:
$$
2{,}363{,}904\ \leq\ \operatorname{rank}F_{\rm ord}^{(27)}\
\leq\ 2{,}366{,}464.
$$
The gap is **2,560** actual directions. The next calculation is to test the metric- and algebraic-matter-preserving lower-boost source responses in the cokernel of the high-frame map. The present modular deficits are not characteristic-zero upper bounds on that map or on the whole source. The [paired CPU/GPU measurements](physical-fk-grade27-gpu-rank-20261119.md) record the performance and exact arithmetic checks.

The finite-field high-frame deficit admits a [complete Weyl-character check](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g27-Cartan-H3-mod257-deficit-character.json). Its 2,560 missing coordinates occur in 13 target-supported Cartan sectors. The character equals a positive sum of 12 distinct Weyl characters (one with multiplicity two), verified by equality of the full Weyl numerators. That identity is an inventory of the finite-field deficit, not an invariant splitting or an upper bound in characteristic zero. A [five-mode whole-label Clifford restriction](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g27-closed-matter-subcube5-full.json) gives an independently checked lower bound of 504,320 for the conditioned $U$ rank, below the complete Cartan bound.

The entire typed grade-27 domain has dimension 32,618,496 on the minimal active column. The independent ordinary vector gradient has dimension 1,786,880 at this grade: its longitudinal scalar, transverse vector and opposite-null scalar parameters have radical degrees 12, 13 and 14, respectively. Consequently the present curvature-rank interval bounds the null curvature kernel modulo vector gauge between **28,465,152** and **28,467,712**. These are source dimensions, not physical polarizations.

## Grade 25: exact metric rank

The same literal diagonal packet lifts work at grade 25, whose three metric outputs have radical degrees 15, 14 and 13. The one-radical action gives 16, 1,080 and 25,200 formal rows. The 4090 returned full row rank modulo 257 on all 48 XOR blocks. The literal boost support was replayed on every metric term, so summing the independent packets and applying the invertible active parity gives exact metric-curvature rank **6,731,776** on the minimal column. The [rank receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g25-metric-triangular-exact.json) does not test the grade-25 matter map.

The top grade-25 $n\wedge C'_{15}$ packet is also [onto at fixed metric](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g25-metric-top-matter-exact.json). Each of the 16 joined formal blocks has rank 1,611, attaining all 25,776 formal rows. The independent matter gain is $576\cdot256=147,456$, so the exact rank of these first grade-25 outputs together is **6,879,232**. The transverse $T$, $b$ and $U$ packets remain open there.

## Grade 27 closed: all 2,560 missing directions filled

The [joined-frame certificate](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-grade27-augmented-ordinary-ranks.json) tests the 13 deficient high-frame sectors with the literal $H_{+1}$ operators added. In every affected sector the rank test includes the transverse metric, $C'$, $T$, $b$ and $U$ simultaneously. It uses the full $H_{+3}$ sector and first selects an exact $H_{+1}$ basis for the metric and $C'$ rows on each Fock coefficient. A further 1,536 lower-frame columns per sector test the remaining directions. Selection of a subset cannot inflate rank. A random-column control without the metric and $C'$ basis fell below the already-known lower bound and was not used to infer a deficit.

Native sparse assembly and independent ordered active/radical multiplication agree on sampled columns. The independent raw target Cartan eigencheck includes the metric and $C'$ as well as the original matter outputs. The first three completed pivoted matrices also match independent CPU ranks. At weight zero, the GPU reduced the literal 13,968 by 41,872 projected matrix and attained the complete independent target ceiling of 13,608. All 13 sectors attained their ceilings, filling the entire high-frame deficit. The lower two metric packets can still be chosen first, by the already-certified triangular boost order.

The [exact full-source receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-grade27-complete-ordinary-kernel.json) now gives:

| Grade-27 quantity | Exact dimension |
|---|---:|
| Full typed source | 32,618,496 |
| Joint ordinary curvature rank | **2,366,464** |
| Ordinary curvature kernel | 30,252,032 |
| Ordinary vector gauge image | 1,786,880 |
| Curvature kernel modulo vector gauge | **28,465,152** |

This closes the whole frozen source at the specified null grade. It does not construct either of the missing regular polynomial matter gauge arrows.

The independent grade-25 high-frame $T,b$ [finite-field solve](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-g25-high-Tb-rank-lower-bound.json) reaches 8,840 of 11,160 formal rows while preserving metric and $C'$. Its exact lower bound is another 2,263,040 actual rows, giving a full grade-25 joint lower bound of **9,142,272**. This is not a characteristic-zero upper bound on the $T,b$ packet. The next source calculation is the lower-boost response into that packet and the coupled $U$ residual.
