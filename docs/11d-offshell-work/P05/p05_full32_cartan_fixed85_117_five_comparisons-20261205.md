> **Correction: physical interpretation withdrawn.** The archived arithmetic is reproducible, but its mixed Casimir operator had a reversed product. This result does not decide the intended field or wave test. See the [operator correction](p05_full32_cartan_mixed_order_correction-20261205.md).

# Five other third roots with 85 and 117 fixed

Tested the same 125 ordered correction coefficients and target on 126 literal coordinates for each alternative. On these coordinates changing the third root from 133 to r gives exactly P+(133−r)Q, including on the target and both pole columns. For the first 111 coordinates, Q is recovered from the archived exact difference between the pinned and (85,117,165) matrices divided by 32. The remaining lower receipts carry Q explicitly.

| Third root | Coefficient rank mod 65521 | Augmented rank mod 65521 | Selected minor mod 65521 |
|---:|---:|---:|---:|
| 189 | 125 | 126 | 1811 |
| 221 | 125 | 126 | 49743 |
| 253 | 125 | 126 | 4475 |
| 285 | 125 | 126 | 49698 |
| 357 | 125 | 126 | 58801 |

A nonzero augmented minor of order 126 proves characteristic-zero inconsistency because there are only 125 unknowns. A rank below 126 modulo one prime does not prove consistency. The listed minor is for the literal selected row order in the certificate. A reverse determinant check and a replay using only the bundled inputs agree. The comparison covers these five cubic operators on the pinned model, not all higher-degree operators or irreducibility.

[Standalone certificate and inputs](p05_full32_cartan_fixed85_117_five_comparisons-20261205.tar.gz), SHA-256 `35f3337ce178b44b36165baa56245963f806011042185c7f4ae206e340718ea5`. After extracting, run `python3 check.py replayed.json inputs` and compare with `certificate.json`.
