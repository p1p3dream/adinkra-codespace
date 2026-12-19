# Direct Weyl 32111: the right constraint space

For the archived 17,755 by 7,758 matrix H, the rank is 7,734 over the field with 65,521 elements. Shortest-row elimination, choosing within each row a least-incident column, produced 7,734 pivots. The receipt lists the original row and column indices in pivot order. Reverse substitution gives 24 sparse vectors with identity on the free coordinates. Each vector was checked against every original row, so the vectors form a basis of the entire modular right kernel.

Elimination used 363,582 arithmetic slot visits; the total including backsolves and original-row checks was 2,079,174. This solves the static constraints only. It does not test any of the four physical covectors, which were not saved in the stopped run. The outstanding test is their pairing with this basis in the archived key order. No change to the field fit or irreducibility follows from this rank.

[Kernel and pivot certificate](p05_full32_metric_d9_weyl32111_sparse_kernel-20261204.json)
