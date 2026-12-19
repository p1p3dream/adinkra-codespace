> **Correction: physical interpretation withdrawn.** The archived arithmetic is reproducible, but its mixed Casimir operator had a reversed product. This result does not decide the intended field or wave test. See the [operator correction](p05_full32_cartan_mixed_order_correction-20261205.md).

# Four exact held-out obstructions to the pinned three-root family

The 125 original equations fix one rational coefficient vector in the pinned 85/117/133 test. None of four independently produced subsequent rows is satisfied by that vector. No refit was made. Each row separately gives a direct characteristic-zero contradiction, including when the earlier frozen rational vector is not used to compute the rank.

| Held-out site | Exact target | Predicted minus target mod 65521 | Augmented determinant mod 65521 |
|---|---:|---:|---:|
| positive:19 | 2462251573790952652800 | 55105 | 15247 |
| positive:14 | 570836483608879678095360 | 22192 | 62727 |
| positive:10 | 617134921828395909120 | 38672 | 9114 |
| singleton:116 | 9888377067746898739200 | 4325 | 10043 |

All determinants use the stored order of the original 125 rows and columns, the held-out row last, and the literal target as the last column. The coefficient determinant is 62610 modulo 65521. Direct elimination on each original 126-by-126 augmented matrix gives the nonzero final column values tabulated above. All denominators are units at the prime, so the coefficient and augmented ranks are 125 and 126 respectively over the rationals. This is not an inference from failure of a modular solver. The JSON also records the exact rational prediction and exact rational residual for each row. A separate raw-rank audit reproduced all four determinants without reading the frozen prediction.

Scope: the pinned plus-sector homogeneous correction domain, the three quadratic Casimir labels 85,117,133, original Cartan field/gauge presentation, and both pole tails. This does not exclude a larger packet or an ordinary wave carried by a successive subquotient. The pinned simple-factor existence result remains intact. The proposed next discriminator is the actual inclusion of the three-bin stage into a four-bin stage adding 165, not a refit of the rejected three-bin representative.

Replay: extract the evidence archive into an empty directory and run `python3 holdout_obstruction.py .` there. The archive includes the canonical fitted ledger, frozen coefficients, four complete literal ledgers, audit files and binding manifest. No physical contractions are needed for the rank replay.

* [p05_full32_cartan_three_root_four_holdout_exclusion-20261205.json](p05_full32_cartan_three_root_four_holdout_exclusion-20261205.json): `2135d8fa43a180e20a7bdb5c50dd746d5b7a9c224ff68c729281ec8cddaec490`
* [p05_full32_cartan_three_root_four_holdout_exclusion-20261205-independent.json](p05_full32_cartan_three_root_four_holdout_exclusion-20261205-independent.json): `4674680ec5d357ff3c64b61066ba6b2afad46ade67025639668652548a548894`
* [p05_full32_cartan_three_root_four_holdout_exclusion-20261205-evidence.tar.gz](p05_full32_cartan_three_root_four_holdout_exclusion-20261205-evidence.tar.gz): `6874d52233e6a5f17bcb59a67b7fc43b3644ce0002f3b29f8eda4f75133834f7`
