# Marked D5 lowering atlas for the first excited 84 probe

This builds exact source tensors in the calibrated signed D5 frame for the B5 hook 3003, with no seed, physical rows, or previous rank replay. The source model and direct signed projections are given in the adjacent excited84 source preflight.

Use split order X1…X5,Y1…Y5,p and the same signed simple roots as in the 1144 marked frame. The field is Q(c), c²=−1, c→41224 at the declared prime. The unit probe is ℓ⊗(ℓ∧u), with u=w₂∧w₃∧w₄ and ℓ=w₆/2. Its detector contract is +u. Write I_p for wedge by p on the form slot, G for the coevaluation/wedge map, and H for the coevaluation/contraction map defined in the preflight. The chosen highest normalizations in the atlas are:

| Branch | Highest vector | Number of words and length |
|---|---|---|
| 120 | p⊗(p∧u) + 4G(u)/7 | one empty word, coefficient 1/16 |
| 210 | p⊗α + I_p H(α)/4, α=X1∧X2∧X3∧X4 | two length-one words |
| 945 | I_p(X1⊗(X1∧X2∧X3)) | six length-four words |
| 1728 | X1⊗(X1∧X2∧X3∧X4) | twelve length-five words |

For any candidate intertwiner, apply each word in marked-vstar.json to the target highest vector assigned to that branch by the above normalization, multiply by its recorded coefficient, and sum. Word records are [zero-based chronological roots,[real numerator,c numerator,denominator]], the integers serialized as strings. Do not reverse word order, renormalize the 120 empty-word coefficient, or change c only on the mixed 210/945 branches. Literal highest and split-projection tuples use a first vector slot and four increasing exterior slots.

The verifier checks all highest weights and positive roots, all wedge and trace equations, and exact back-substitution of every word into its source projection. It verifies unit-denominator pivots at 65521, then transports each signed tensor to the normalized SQPGATE1 ambient frame and compares term by term against the independently constructed p,n projections. Their sum is exactly the unit probe, with coefficient −1 at ambient tuple (6,[2,3,4,6]) in ascending exterior order.

Reproduce with the release Rust executable without arguments; compare its JSON bytes to marked-vstar.json. The signed root order and frame basis are the same as the existing marked 1144 source (including its independently checked archived Clifford commutators), but that producer or any previous rank panel is not run here. This atlas enables abstract source evaluation only; it does not establish occurrence or physical comparison.
