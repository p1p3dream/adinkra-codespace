# One genuine C10 vector copy gives exact seven-row membership

The first read, ((22222;mathrm{left},0,mathrm{right},0)), has (H=26738688i/33781) in characteristic zero. With the four previous columns it gives one common polynomial combination matching **all seven** archived source rows. The other 75 pair IDs were not evaluated. This is seven-row membership, not a fit of the remaining theta-nine source, nor a completion of the vector block.

## Complete vector-isotype inventory

Decompose ((Lambda^{10}S)^*) and (Gamma_3otimes S^*otimes V) by exact Weyl alternating sums. The two character dimension sums are (64512240) and (1982464), respectively. The common summands below supply exactly the 76 matched pairs, agreeing with the independent vector multiplicity (76). Each row lists the multiplicities before taking the (q_0) kernel, not the rank of its source reads.

| Highest weight | Left | Right | Pair count |
|---|---:|---:|---:|
| 32221 | 2 | 1 | 2 |
| 32211 | 4 | 1 | 4 |
| 32111 | 3 | 2 | 6 |
| 32110 | 3 | 1 | 3 |
| 32100 | 2 | 1 | 2 |
| 31111 | 1 | 2 | 2 |
| 31110 | 3 | 1 | 3 |
| 31100 | 2 | 1 | 2 |
| 22222 | 1 | 2 | 2 |
| 22220 | 1 | 1 | 1 |
| 22211 | 2 | 4 | 8 |
| 22210 | 1 | 2 | 2 |
| 22200 | 2 | 1 | 2 |
| 22111 | 3 | 6 | 18 |
| 22100 | 1 | 3 | 3 |
| 22000 | 1 | 2 | 2 |
| 21111 | 1 | 7 | 7 |
| 11110 | 1 | 4 | 4 |
| 11100 | 1 | 3 | 3 |

Preflight fixes the prior exterior cap at 13,000 and sorts the viable blocks by the product of exterior highest slice size and required weight-dependency nodes. The first is 22222: left highest slice 457, raw right slice 11, and respective highest multiplicities 1 and 2. The literal raising and right pure-spinor trace matrices have minors 56305 and 41224 modulo 65521, with ranks 456 and 9. The selected maps are the first pivot-normalized left and right highest vectors, with 45 and 6 supported entries. The right vector tensor is contracted against (2k=e_0-e_1), verified on the single adapted longitudinal vector slot. The left evaluation is the actual adjoint of (q_0), using the degree-ten exterior word. There were 64 sparse weight packets on the support of (H), and 104 for the full seven rows. The single residue gain is (H=61827mod65521); no other copy pair was read.

## Exact promotion and one shared fit

The second checker reuses the archived selected word tree and the same two pivot normalizations. It lifts the sparse highest vectors to Gaussian integers and checks all five raising operators on each, and the eleven quadrics on the right. The exact torus matrix and normalized root actions are rebuilt from the signed Clifford matrices. The matching weight projection is then performed using actual right descendants and their exact contravariant Grams. Every factored right solve is checked by substitution, and the left uses a sparse transpose of the exterior lowering tree. It does not reselect descendants or rerun the modular basis search. The right read used 192,048 moves and the exact exterior dual used 11,320,276, both below the 15 million limit. All seven exact values reduce to the archived residues.

For the fixed normalization, the new column is
[
 c=left(-rac{4096i}{33},rac{16384}{55},-rac{8192}{165},
          rac{4096i}{33},-rac{4096i}{11},
          -rac{28672}{165},-rac{28672}{33}ight).
]
Its overall phase is different from that of the older columns. Keep the Gaussian values; stripping the old row phases and taking only real parts would drop the new column. The exact common coefficients in order (C_{22},C_{013},L_{4eta},L_{4Pi_T},c) are
[
 left(-rac{584279}{5922201600},-rac{341}{322560},
        rac{2507}{121856},rac{23}{1792},
        -rac{101959i}{280756224}ight).
]
The determinant in pivot row order (0,5,2,4,6) is (16355235463168/20625). Substituting the same five coefficients on **all seven** rows gives seven exact zeros. The fifth direction is therefore a genuine characteristic-zero fit on the stated block, not a prime-only coincidence. All seven rows still annihilate (M_k B_8) by support, so no prior kernel or lower primitive was fixed. Each correction starts at theta nine and leaves the earlier top unchanged. No additional source word, holdout, or old top row was evaluated.

The [receipt](p05_full32_metric_c10_vector_exact-20261203.json) records the exact column and solve. The [replay input](p05_full32_metric_c10_vector_exact-20261203-input.tgz) contains the 76-pair inventory, selected word tree, seven residues and sparse highest inputs and outputs. Extract it into a fresh local directory and pass that directory to the [exact checker](../../../scripts/offshell11/p05_full32_metric_c10_vector_exact.py). The independent [modular selector](../../../scripts/offshell11/p05_full32_metric_c10_vector_pairs.py) is retained for provenance.
