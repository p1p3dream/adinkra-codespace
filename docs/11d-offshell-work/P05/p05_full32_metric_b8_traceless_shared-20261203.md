# Factored target Gram and shared exterior work on the traceless chart

**Result.** Three unfinished nonextremal types now complete: (42110,32211,32221). They add 12 genuine columns to the [96-column checkpoint](p05_full32_metric_b8_traceless_raising-20261203.md), without replaying any saved columns. The scalar-joined characteristic-zero lower bound rises from **36 to 38**. The trace-subtracted controls are now contained in the computed **residue** span, with explicit coefficients checked against all 42 rows. No characteristic-zero control containment or corrected-residual exclusion follows.

## Check the packet span and solve its true Gram once

The selected target Gram is unchanged. Factor it by sparse symmetric elimination, with unit (1	imes1) or (2	imes2) pivots. For each right copy and weight, select an independent basis of the literal packet right-hand sides, verify the packet-span matrix exactly, and solve the Gram equation only on that basis. All (Gx=b) identities on the independent right-hand sides are checked modulo the good prime. The packet relation, already verified, reconstructs all other solutions. Work counts include the factorization, RHS rank selection, solves, and both validations. The source and exterior transports are unchanged, and the full right-copy norms and nonextremal boost-lowering steps are retained.

For each left copy the exterior tape is visited on the union of needed word nodes for all new right copies. Each node's exterior covector read is used once per packet; the right coefficients remain distinct. At (32221), four withheld rows per new column were summed via the corresponding individual RHS with the opposite contraction order, on the same literal vectors. All holdouts match; for example row 41 gives (48753,49196,54743). No holdout recomputed a sealed column.

| Type | New pairs | Abstract work including RHS checks | Right moves | Exterior moves |
|:--|--:|--:|--:|--:|
| 42110 | 1 | 5250134 | 1335290 | 5919080 |
| 32211 | 8 | 6329809 | 5769526 | 10708857 |
| 32221 | 3 | 13856968 | 5619198 | 8404999 |

For (32211), sharing replaces 9227 separate word visits per left copy with a 2344-node union. For (32221), 9498 separate visits reduce to 3208. The three jobs ran sequentially in 9.22 s, 17.91 s, and 16.39 s, with peak RSS at most 279,822,336 bytes. No caps were increased.

## Exact scope of the remaining blockers

The (32111) continuation carries forward 12,226,675 already committed exterior moves, leaving 2,773,325. The selected exterior word tree is byte-hash identical to the earlier tree. Any shared **forward** union for all seven missing pairs must include the failed ((mathrm{left},mathrm{right})=(1,2)) tape, which already needed at least 2,773,328 moves to reach its failed node. Thus even perfect sharing across these copies cannot finish that unchanged forward union in the residual budget. This is not a bound for a different exterior realization.

The last two (42111) pairs remain blocked in abstract preflight, now at selected Gram assembly rather than target inversion. The fixed 15M meter first trips at 15,000,030 terms, before any literal descent.

## Joined chart

For the 108-column traceless union plus the sealed scalar, both with and without the control columns, the residue ranks ((M,JM,M(ker JM),[Mmid r])) are ((38,6,32,39)). The same selected unit top minor 39622 proves the lower bound over characteristic zero. The augmented residue minor does not give an exclusion without an upper bound. Nine boost-eligible pairings remain.

[Receipt](p05_full32_metric_b8_traceless_shared-20261203.json) · [Factor checker](../../../scripts/offshell11/p05_full32_metric_b8_traceless_factor.py) · [Shared tape checker](../../../scripts/offshell11/p05_full32_metric_b8_traceless_shared.py).
