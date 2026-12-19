# Projected raising coordinates for the remaining traceless B8 blocks

**Result.** The new selector adds eight genuine columns to the [Weyl-transported 88-column chart](p05_full32_metric_b8_traceless_weyl-20261203.md). The characteristic-zero top rank is at least **36** after the scalar join, and at least **38** with the trace-subtracted controls. The corrected residual is still outside both computed residue spans. This does not exclude a characteristic-zero solution.

## Rank-revealing recursion on actual raising coordinates

Below the highest weight of an irreducible, the joint map of the simple raising operators is injective in characteristic zero. For a weight of known multiplicity (m), take the candidate words (F_j u) from already certified parent bases. Compute lazy rows of the joint raising map on those candidates using
[
 E_i F_j u=F_jE_i u+delta_{ij}H_i u .
]
The root and coroot constants are still bound to the literal frame. Stop probing when the selected raising rows and lowering-word columns give a unit (m)-minor. These actual words form a basis: the unit minor gives independence and the character gives the upper bound. Solve the other candidate coordinates against the same rows. Compute only the selected Gram blocks by contravariant adjointness. At the physical pairing weights the full selected Gram is used, with the original copy-specific highest norm.

The checker uses sparse multiply counts and materializes no square candidate Gram. The receipt contains the selected word trees, every unit raising minor, the size of each weight space and work by phase. The proof does not assume injectivity after reduction: the actual modular unit minors provide its local certificates. The formula was checked on the two sealed (41000) entries, using standard and alternate Weyl representatives. Both reproduce 33147 and 26787. No full saved column was replayed. Nonextremal words still carry the full mixed-boost tensor through every boost-lowering step before contracting the polarization.

## Bounded evaluation

| Type | New pairs | Abstract work | Right moves | Exterior moves |
|:--|--:|--:|--:|--:|
| 32111 | 5 of 12 | 1565883 | 1585028 | 12226675 |
| 32210 | 2 of 2 | 5214475 | 1678329 | 8903021 |
| 32220 | 1 of 1 | 6451824 | 976703 | 4083011 |

The sixth (32111) pair reached the exterior-work cap at the next 2,773,328 attempted moves; its five earlier IDs remain sealed. The other four unsolved types stop in abstract preflight: (42110) at raising-pivot elimination, and (42111,32221,32211) at the selected target Gram inverse stage. No literal descent was started in those preflights. The pilot took 23.65 s at 200,900,608 bytes peak RSS; the subsequent sequential feasible batch took 16.27 s at 211,206,144 bytes. No caps were increased.

## Corrected residual

| Columns | Top rank mod 65521 | Diagonal rank | Diagonal-preserving image | Augmented by (r) |
|:--|--:|--:|--:|--:|
| Scalar plus 96 traceless columns | 36 | 6 | 30 | 37 |
| Same plus trace-subtracted controls | 38 | 6 | 32 | 39 |

The selected top minors 42706 and 22349 are units and give characteristic-zero lower bounds. The two controls still add two directions modulo the checked prime. There is no unit 42-row minor, no residue lift of (r) in these columns, and no matching characteristic-zero upper bound. Twenty-one boost-eligible pairings remain unevaluated.

[Receipt](p05_full32_metric_b8_traceless_raising-20261203.json) · [Checker](../../../scripts/offshell11/p05_full32_metric_b8_traceless_raising.py).
