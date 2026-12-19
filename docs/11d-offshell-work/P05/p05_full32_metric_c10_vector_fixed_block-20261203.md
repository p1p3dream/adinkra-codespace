# Fixed theta-nine block: three new vector directions and the first cap

Three previously untested vector pairs add three independent quotient directions. The source is not in their span together with the five prior columns. The next pair, ((22220;0,0)), reached the exterior descent cap without producing a column. This is a tested-span result only: 72 of the 76 reconciled vector pairs still have no completed read.

## Frozen target and quotient

Use the 18 non-forced orbit representatives of the [sextuple receipt](p05_full32_metric_theta_nine_sextuple-20261203.json), followed by the three prior cross-sextuple rows. That gives 21 distinct literal rows. The full old seven-row check is retained: old rows (0,1,2,3,4,5,6) are fixed rows (0,1,7,0,18,19,20), with a minus sign for old row 3 and plus signs otherwise. The signed relation holds for all genuine columns. It does not freeze any previous top or lower-field freedom.

The five old pivot rows on this numbering are ((0,19,7,18,20)). Denote their five-column matrix by (A_p). For every full read (c), use
[
 Q_i(c)=c_i-A_iA_p^{-1}c_p.
]
The receipt stores the exact Gaussian subtraction coefficients and all 21 entries of (Q(s)) from the saved source. No source was recomputed. The vector-weight packet plan used 328 packets with only 14 distinct evaluated right packets, sharing the right solve before the literal exterior reads.

## New coverage

| Highest weight | Left ID | Right ID | New quotient pivot row | Unit pivot mod 65521 | Exterior moves |
|---|---:|---:|---:|---:|---:|
| 22222 | 0 | 1 | 2 | 12564 | 8,294,565 |
| 22200 | 0 | 0 | 4 | 32839 | 593,040 |
| 22200 | 1 | 0 | 5 | 48730 | 5,334,392 |

These are normalized genuine isotype pairings. The first uses the previously saved right kernel's second free coordinate, with a literal characteristic-zero verification of its highest equations. The new 22200 pairings use the character-backed highest nullities, good-prime unit highest pivots, and admissible Gram projection. All full and quotient residues are retained with IDs. The prior 22222 pair ((0,0)) was not replayed.

The independent arithmetic audit finds quotient minors 37058 on the three new columns and 40928 with the source appended. The corresponding full fixed-block ranks modulo 65521 are 8 and 9, with unit minors 24617 and 57346. Because only eight columns were tested, this proves exact nonmembership in that span of eight characteristic-zero lifts. It does not give an upper bound for any larger vector-copy span or for the full allowed domain.

For further reads, one prime-local quotient functional on the 21-row numbering uses weights ((0,39224,50350,37058)) at indices ((2,4,5,9)), after applying (Q). It kills all three added quotient columns and reads 40928 on the residual. Use the full quotient vectors for rank and membership, not just this scalar.

## First blocker

For ((22220;0,0)), the left highest matrix reaches rank 1735 on 1736 columns with unit 46591; its normalized support is 1346. The right reaches rank 29 on 30 columns with unit 48, and its sparse read completes in 351,441 moves. The shared forward exterior descent crosses the existing 15,000,000 move cap at **15,000,002**, selected node **487**. That pair has no completed full read and is not a zero. Its saved highest input and output files permit a dual or factored restart without a highest solve. No later pair was started. The run took 40.58 seconds with 291,192,832 bytes peak RSS. No extra source row, sextuple or old top replay was used.

[Receipt](p05_full32_metric_c10_vector_fixed_block-20261203.json) · [Arithmetic audit](p05_full32_metric_c10_vector_fixed_block-20261203-audit.json) · [New highest inputs](p05_full32_metric_c10_vector_fixed_block-20261203-input.tgz) · [Checker](../../../scripts/offshell11/p05_full32_metric_c10_vector_fixed_block.py).
