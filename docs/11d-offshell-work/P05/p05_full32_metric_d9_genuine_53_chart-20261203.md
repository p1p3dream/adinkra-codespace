# Genuine rank 53 on the full compact chart

**Result.** The 52 sealed genuine pivots extend to a **53-row unit 11281 mod 65521**. The new generator is scalar (22111), left/right ((0,0)), with (q_0h_-). It adds natural coordinate **54** (zero-based), the quotient word ((0,1,2,4,8,9;21,23)). Thus one genuine lift fits these 53 coordinates in characteristic zero. This does not decide the remaining 51 coordinates of the chart.

## Target and units

Use the unrescaled finite comparison on the raw metric Euler input. The physical metric convention multiplies the whole right-hand side by (-1/16), not the genuine columns. For each sealed top row, undo the historical diagonal subtraction and the factor (20D), (D=3448023220224000). The target is the literal coefficient of (-Theta(v)(5F_B-16F_E)/(5D)) in the archived two-path convention. The ledger stores the full coefficient expressions and imported residues in natural row order. Of the 42 top entries, 22 have no spectator exterior contraction, three more are imported as exact Gaussian numbers from the two-seed comparison, and 17 are stored as exact factored coefficient expressions, not newly evaluated Gaussian numerators. No prefix source or top contraction was repeated.

The ten sealed quotient rows import their existing exact Gaussian values, including the zero beta read. Of the remaining 52, 27 vanish because (Theta(e_{20})=	heta^5) and contraction by the quotient dual leaves this factor. The other 25 were computed, all nonzero. For each, the independently inserted 16 and 18 coefficients of (E=P_6(q_0 C_{10}+Theta y_8)) recover the same value after the exterior insertion sign and factors (1,-i), respectively. Each read keeps the six momentum path terms, the cubic/hook contribution and the vector contribution. This consumed 34.30 s, 1,013,350,400 bytes peak RSS and 200,800,736 source cofactor moves. The 37 native transactions used 57,111,421 total moves; maxima were 3,763,370 moves and 1,990,661 live entries per transaction.

## Rank certificate and the remaining Schur subtraction

On the 14 requested quotient rows (the ten old and the first four new), keep the six earlier gauges in their sealed order. Their first six rows give unit 15196. Subtract their combination with coefficients
[
 (53557,13882,13882,0,65520,11619)
]
from the new scalar gauge. On all ten old quotient rows the result is zero at the good prime; its four new reads are ((0,0,48417,0)). Every gauge column has exactly zero top. Thus the appended column makes the enlarged determinant block triangular **after a residue column operation**, independently of the unmeasured lower-left entries of the other old pivots. The determinant is (50998cdot48417=11281mod65521). This is not an assertion that those residue correction coefficients also zero the old rows over (mathbb Q(i)). The unit ensures that exact interpolation on the larger minor exists.

For membership in the rest of the chart the old lift is fixed by
[
 u=T^{-1}y_T,qquad w=G_o^{-1}(y_o-Q_o u),qquad
 z=y_n-Q_n u-G_n w.
]
Here (T) is the old top square; (Q_o,Q_n) are the corresponding quotient reads of its pivots; (G_o,G_n) are the quotient reads of the old ten exact top gauges. The ledger retains these generator IDs and the literal row labels. It records the partial subtraction by the seven fully read top columns, not a completed numerical Schur residual. In particular, raw target 0 at coordinate 54 becomes 5587 modulo 65521 after subtracting just that known part of the old top lift. Thirty-four further direct columns have nonzero old top coefficients at this prime; two old (22100) gauge columns also lack their off-block reads. Missing reads are not filled with zero.

The first genuine batch completed 15 gauge columns in 92.11 s and 789,430,272 bytes peak RSS. The (22100) combined candidate group reached the unchanged 15-million-move cap in exterior descent. The independent direct batch sealed seven scalar columns before a historical one-copy metadata field was absent for (41000); the one-copy normalization resolver has been added for a later continuation. No replay or larger batch was needed to certify rank 53. There is no full-chart fit or exclusion.

[Rank and Schur receipt](p05_full32_metric_d9_genuine_53_chart-20261203.json) · [104 targets](p05_full32_metric_d9_genuine_53_chart-20261203-target.json) · [Literal read and import inputs](p05_full32_metric_d9_genuine_53_chart-20261203-input.tgz) · [Arithmetic replay](../../../scripts/offshell11/p05_full32_metric_d9_fixed_chart_schur.py).
