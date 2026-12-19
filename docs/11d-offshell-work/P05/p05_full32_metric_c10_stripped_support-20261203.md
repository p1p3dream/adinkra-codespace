# Stripped theta-nine support: complete orbit compression and first new block

After stripping (Theta(v)), the a-line signed group compresses the 1,093,092 theta-five-present M-free rows to **830 non-forced orbits**. The old fit seeds 21 of those orbits. The first previously uncovered complete block has 24,024 eligible rows and needs only 18 literal source/column reads. The frozen coefficients fail on 2,112 of its rows. Their first exact residual is (1469/5040); a quotient row against the saved pivots excludes the tested six-column family even with its full old kernel.

## The stripped comparison and its legitimate transports

At the specified (a,v), (q_0Theta(v)=0). Thus the factored contribution and source are (-Theta(v)q_0D_9) and (-Theta(v)y_8). Strip this common formal factor and compare (q_0D_9) with (y_8) on five-radical, three-active words. To recover the original coefficient, insert index 5 into the increasing word and multiply *both* reads by (-(-1)^{	ext{position of }5}). Eligibility for that literal insertion excludes index 5 from the stripped word.

Neither stripped polynomial contains the spectator. Use the stabilizer of the (a)-line inside the previous 688,128-element signed transverse group, without requiring that it fix the (v)-line. This stabilizer has order 5,376; each of (1,-1,i,-i) occurs 1,344 times as the (a)-phase. Its fourth power is 1 for both lambda-degree-four polynomials. The earlier 384-element line stabilizer is recovered by additionally fixing the (v)-line. The same generator checks bind (k), the transverse Euler polarization, and both literal momentum-linear component arrows. Signed exterior transport is valid here because these actual signed permutations preserve ({16,18}) as a set, and hence preserve the complementary coefficient subspace. The momentum-line quotient alone would not justify deleting two variables. The group can move stripped rows through words containing 5, because the transport acts before projecting to the fixed (Theta(v)) coefficient.

The unsigned image has 336 permutations and the diagonal kernel has order 16. Its binary sign basis, and all signed (a)-line elements, are archived. First compute each radical five-set orbit. At its representative use the setwise unsigned stabilizer on the 364 active triples. Sign tests use both the diagonal kernel and any negative signed stabilizer on the active orbit. The sign from a chosen lift is unique on nonzero orbits, since all diagonal characters then act trivially. For each active orbit of size (d), its eligible-row contribution is (d) times the number of radical sets in that orbit that lack 5. This accounts for each literal row once.

| Stripped eligible sector | Orbits | Rows |
|---|---:|---:|
| Forced zero for both polynomials | 4,830 | 956,424 |
| Non-forced, seeded by the old exact fit | 21 | 2,220 |
| Non-forced, not previously seeded | 809 | 134,448 |
| Total | **5,660** | **1,093,092** |

All 40 radical five-set orbits have an eligible representative. The 9,240 rows reached from seeded forced-zero orbits are already included in the forced-zero total and are not added again.

## Complete first new block

Before reading any coefficients, take the first lexicographic eligible radical representative with a non-forced active orbit and no previously seeded non-forced orbit. This is ((0,1,2,3,4)). Its full radical orbit has 84 sets, of which 66 lack index 5 and are eligible. The 124 active orbits comprise 106 forced and 18 non-forced. Exact evaluation on the 18 non-forced representatives and signed transport cover all (66cdot364=24024) requested rows of the block. Of the 2,904 non-forced rows, 792 match and 2,112 fail; 12 literal representatives fail. The other 21,120 rows are forced zero.

The first stripped failure is ((0,1,2,3,4;17,24,28)). The full (Phi_1) source is (599/3780), and the sealed factored prediction is (-2011/15120). Reinserting index 5 has prescription sign (+1), so the original residual is also (1469/5040).

Retain all six columns of the factored family. The old rank-five certificate and the zero first-column read imply the full old kernel is the first coefficient line. Its column also reads zero at this first failure, so that freedom cannot repair the row. With (R_p) ordered as old rows ((0,4,12,18,19)), the exact functional is
[
 L=R_* - 2R_0 +4R_4-rac{39}{8}R_{12}+6R_{18}-4iR_{19}.
]
It annihilates all six tested columns and reads (1469/5040) on the combined source. This is a characteristic-zero exclusion for the six-column span jointly with the old pivots, not for the full (D_9) factor space or the full (C_{10}) domain.

No coefficients were refit. No old source or zero-sector rows were recomputed, and no prior top or higher companion was evaluated. Runtime was 4.91 seconds with 968,097,792 bytes peak RSS. The source and column cofactors used 219,402,000 counted sparse contributions under the existing cap.

[Exact receipt](p05_full32_metric_c10_stripped_support-20261203.json) · [Quotient audit](p05_full32_metric_c10_stripped_support-20261203-audit.json) · [Signed stabilizer listing](p05_full32_metric_c10_stripped_support-20261203-stabilizer.txt.gz) · [Checker](../../../scripts/offshell11/p05_full32_metric_c10_stripped_support.py).
