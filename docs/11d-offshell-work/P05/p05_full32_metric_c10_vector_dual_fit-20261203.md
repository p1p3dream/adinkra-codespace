# Exact fit of the complete fixed-sextuple theta-nine block

**One common 12-column combination matches all 364 rows of the fixed sextuple and all seven original rows.** Exact rank and augmented rank are both 12 on the frozen 21-row block. This is a fit on the specified slice with the prior cross-sextuple rows, not a full theta-nine or higher-degree result.

## Transposed restart and new vector copies

For a selected lowering word with parent (p) and last root (F_j), the dual read recurses by
[
 langle e_m,F_jE_pangle
   =sum_{m'} (F_j)_{m,m'}langle e_{m'},E_pangle .
]
Cache by parent-path node and exterior mask. This shares identical suffixes across all row packets and does not materialize the forward descendant at node 487. Use the same increasing exterior convention at both ends: remove the output index, insert the predecessor, and multiply the two insertion signs. A depth-one nine-term direct packet on the saved highest vector gives 39306 modulo 65521 on both paths. It is a sign check, not its value on a sealed physical column.

The ((22220;0,0)) high vectors were read from the earlier normalized files. The previous run had saved the right solve metrics but not the array of right coefficients. Those coefficients were regenerated once from the saved high vector and the same 14 distinct packet arguments, reproducing the earlier norm 4081 and 351,441 right moves. The selected tree and regenerated right coefficients are now serialized. No highest solve or forward exterior retry was done for this pair.

The transpose preflight completes at **2,394,112 moves** and **1,103,779 cached states**, below the unchanged caps of 15,000,000 and 2,000,000. On the full fixed quotient it gives a new pivot. Continue only on the cheapest remaining eligible weights, sharing right packets and completing these four reads:

| Pair | Quotient pivot row | Unit pivot mod 65521 | Transposed moves |
|---|---:|---:|---:|
| (22220;0,0) | 9 | 20248 | 2,394,112 |
| (31100;0,0) | 12 | 25405 | 862,557 |
| (31100;1,0) | 13 | 59428 | 862,557 |
| (31110;0,0) | 15 | 34649 | 1,953,483 |

The last read puts the complete quotient source in the modular span. Stop the scan there. Counting the original exact vector and the seven subsequent gains, eight of the 76 vector pairs have completed reads and 68 remain untested. A vector-isotype rank ceiling is not inferred from this stopping rule.

## Exact promotion and full signed transport

Promote all seven subsequent gains together, including the three from the previous batch. Reconstruct their recorded free-coordinate-normalized highest vectors over (mathbb Q(i)), and verify every literal raising equation and every required right pure-spinor trace equation exactly. Reconstruction from residues is only a candidate step. Apply the existing selected word trees and check the exact right-Gram systems by substitution. Strip common denominators from the left highest coefficients and the right packet weights. The native exterior transpose then uses unbounded integers with the same move and cache limits. Every resulting exact column reduces to its saved 21-coordinate residue.

Take columns in order (C_{22},C_{013},L_{4eta},L_{4Pi_T}, (22222;0,0)), then ( (22222;0,1),(22200;0,0),(22200;1,0),(22220;0,0),(31100;0,0),(31100;1,0),(31110;0,0)). The receipt gives the one exact common coefficient vector and the complete 21 residuals. The pivot determinant is nonzero over (mathbb Q(i)); the coefficient vector is not just a modular solution. A separate substitution expands the 18 representatives with the already certified signed orbit map, uses zero on the 308 forced-zero rows, and checks all 364 source entries in the archive. It also checks the seven original rows, so there are 367 distinct matched rows in total. No source production, new sextuple or earlier top row was run.

The modular restart took 7.85 seconds and 277,397,504 bytes peak RSS; exact promotion took 21.62 seconds and 333,135,872 bytes peak RSS. All rows retain the same (M_kB_8) support exclusion and the preceding kernel freedom. No statement follows for other theta-nine sextuples, rows on the momentum support, other spinor points, or the theta-eleven companions.

[Exact receipt](p05_full32_metric_c10_vector_dual_fit-20261203.json) · [Restart receipt](p05_full32_metric_c10_vector_dual_fit-20261203-restart.json) · [Full substitution audit](p05_full32_metric_c10_vector_dual_fit-20261203-audit.json) · [New highest and right input bundle](p05_full32_metric_c10_vector_dual_fit-20261203-input.tgz) · [Exact checker](../../../scripts/offshell11/p05_full32_metric_c10_vector_dual_promote.py).
