# Complete first-coordinate-two traceless slice and boosted continuation

**Result.** All 50 first-coordinate-two pairings are evaluated, with the 13 missing IDs appended to the [prior frontier](p05_full32_metric_b8_traceless_block-20261203.md) and [word continuation](p05_full32_metric_b8_traceless_shapovalov-20261203.md). The scalar-joined top rank lower bound is now **26**, or **28** with the two known trace-subtracted controls. This is not a complete isotype, nor an exact membership or exclusion test for the corrected residual.

## Completing the capped slice

The shared contravariant word method added 3, 2, 2, and 5 pairs at (22210,22222,22220,22211), respectively, before the last (22211) copy hit the right literal budget. Restricting to all-active spin slots and vector boost zero alone still hit the cap. The fixed traceless polarization (U) is invariant under every compact root and the compact Weyl reversal, so the right compact lowering tape can instead contract its vector tensor at the highest vector:
[
  langle F_w z,, q_{mathrm{spin}}otimes Uangle
  =langle F_w(operatorname{id}otimeslangle U,-angle)z,,q_{mathrm{spin}}angle .
]
The full highest vector still supplies the copy norm in the abstract Gram. This step applies only when all remaining roots are compact. It reduces the final (22211) right read from a capped full tensor to 30,918 moves, with four terms in the projected highest vector. Counting the completed previous copies and this read gives 13,955,182 right moves, under the existing 15M cap. The last column is zero modulo 65521; no characteristic-zero vanishing is asserted. No saved pair was reevaluated.

## Continuing through real boost lowering

For the nonextremal types, propagate the full mixed-boost right vector until a lowering word first reaches doubled boost four. Only there contract the compact-invariant vector polarization and discard inactive spin slots. Every remaining step on that word is compact, so this does not move a contraction across a boost-lowering root. The final projection uses the same full highest norms and Freudenthal-certified word bases. On one (31110) word with a compact step **after** the crossing, untruncated and clipped right contractions matched at all three spectator tests, with residues 9938, 18701, 55583. The literal vector support at the cut falls from 2108 to 80. This checked an internal coefficient, not a replay of any sealed chart column.

| New nonextremal type | Pairs | Right literal moves | Exterior moves | Scalar-joined residue rank |
|:--|--:|--:|--:|--:|
| 31110 | 10 | 526029 | 8553678 | 20 |
| 31111 | 7 | 901448 | 10358963 | 23 |
| 32100 | 3 | 463038 | 4521734 | 26 |

The nonextremal batch took 34.29 s, with 187,482,112 bytes peak RSS. The remaining 11 nonextremal types hit the 15M abstract Gram-work preflight cap for this word selector. No literal descent or chart replay was started for those types in this continuation. Their unresolved 41 pairings are not added to the rank bound.

## Joined chart

The receipt binds 76 genuine columns from 15 complete boost-eligible common types. With (Jr=0), the residue rank tests are:

| Columns | Top rank | Diagonal rank | Diagonal-preserving image | Augmented by (r) |
|:--|--:|--:|--:|--:|
| Traceless frontier | 26 | 5 | 21 | not used |
| Plus sealed scalar | 26 | 5 | 21 | 27 |
| Plus scalar and trace-subtracted controls | 28 | 6 | 22 | 29 |

The two trace-subtracted controls are genuine by their defining equivariance but are not contained in the computed residue span. The selected 26- and 28-minors, 31302 and 3435 modulo 65521, give characteristic-zero **lower** bounds. No matching upper bound or exact lift for (r) has been proved. No other isotype, angular read, or (A_6/Y_5) condition was used.

[Receipt](p05_full32_metric_b8_traceless_slices-20261203.json) · [Slice checker](../../../scripts/offshell11/p05_full32_metric_b8_traceless_slices.py) · [Internal boost-word audit](../../../scripts/offshell11/p05_full32_metric_b8_traceless_boost_audit.py).
