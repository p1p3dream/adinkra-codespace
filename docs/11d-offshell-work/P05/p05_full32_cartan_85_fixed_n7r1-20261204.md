# Fixed-bank transpose seals the count-seven degree-one source

The 94 exact trace-first stabilizer vectors were reconstructed once, checked over the rationals, and made durable before any root work. The stored basis and site index have 230,528 nonzero entries. This is the pinned compact scalar, count-seven, radical-lambda-degree-one source. The ideal character dimension is 33, and the literal contraction kernel has dimension 28.

## Fixed-coordinate elimination

For a powered root and a new fixed-column label, consider the restrictions of already saved rows to the visited fixed-column labels. If the new column is independent in that restriction, it introduces no additional relation on candidate rows. Otherwise its exact dependence among visited columns gives a sparse residual of their literal forward images. Take a nonzero site of that residual and apply the powered transpose to the single site. The raw-site index turns the transpose into its row on the original 94 fixed columns. Each accepted row verifies the forward coefficient on every fixed column in its violated dependence, not just a sign in the abstract root formula. A violated relation proves a genuine gain in the exact row rank. This procedure never updates the 94 evaluated vectors during root elimination.

The 61 independent literal root rows cut the stabilizer space to dimension 33, matching the independent global ideal dimension. Five coefficient contraction rows were then read through the same fixed bank and restricted to that root kernel, without expanding its 33 vectors. The joint rank is 66, leaving exactly 28 ordered kernel coordinates. One final expansion gives the required source bank. The read-only independent audit verifies both ranks, checks all 28 coordinate-kernel vectors, and cross-checks one literal expanded site per vector.

| Work stage | Charge |
|---|---:|
| Trace-first reconstruction | 669,716 |
| Fixed-site index | 230,528 |
| Forward candidates and transposed root rows | 3,760,973 |
| Contraction on the root kernel | 318,275 |
| One final expansion | 4,026,158 |
| **Total** | **9,005,650** |

The new bank is 91542b14a9aa9c7a78296857da3be467d43d4b223b132073420a92587319aedc. The earlier dense cap checkpoint and the original 37 rows were not changed. The continuation on the actual target uses this bank and allocates only the remaining part of the same 15,000,000 work cap.

[Source receipt](p05_full32_cartan_85_fixed_n7r1-20261204.json) · [Fixed 94-vector bank](p05_full32_cartan_85_fixed_n7r1-20261204-stabilizer.json.gz) · [Ordered 28-column bank](p05_full32_cartan_85_fixed_n7r1-20261204-source-r1.json.gz) · [Coordinate audit](p05_full32_cartan_85_fixed_n7r1_audit-20261204.json).
