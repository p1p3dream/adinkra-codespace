# Pure 01001 vector-spinor parent: independent high-transfer audit

Date: 2026-10-31. This is a split generic-null DVR result for the specified strict `320` parent, not a global irreducibility theorem.

## Source and variance

The scalar-source `K9,N1` is a nine-dimensional Morita type inside physical `128` tensored with radical degree one. It is not the physical `128` factor alone. The [exact source receipt](../results/direct_splitting_vector_spinor320_k9n1_20261031/receipt.json) verifies its nine independent columns and Spin(9) covariance. The [independent variance receipt](../results/direct_splitting_vector_spinor320_k9n1_20261031/label_variance_independent_audit.json) checks all 36 generator pairs: physical-to-canonical `S` intertwines the canonical primal Fock labels, while `T S` intertwines canonical dual derivative labels. The evaluator consumes the separate `S`-transported Fock payload. Applying `T` once more would be incorrect.

The [pinned source theorem](constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md) proves that both constraints annihilate the complete scalar Morita type `9` over the DVR. Every external `320` component of the six coupling maps is a linear combination of these nine source columns, so membership is componentwise in `320 tensor C_sigma`, for either branch. The two-column modular [constraint canary](../results/direct_splitting_vector_spinor320_k9n1_constraint_canary_20261031/receipt.json) agrees, but is not the membership proof.

The six channels are complete: `320|Spin(9)=4·16+2·128`, and `9 tensor16=16+128`. The [six-coupling receipt](../results/direct_splitting_vector_spinor320_six_k9_20261031/receipt.json) certifies six independent exact gamma-traceless maps and their Lie covariance.

## Corrected high transfer

An earlier high evaluator mistakenly unioned a 16-valued Clifford generator label with an eight-bit radical Fock state. For example, generator `15` acting on state `6` gives signed state `-7`, not bit union `32774`. That earlier minor is invalid. The [corrected high receipt](../results/direct_splitting_vector_spinor320_pure_k9n1_high_20261031/receipt.json) uses the exact `W2` Clifford product and tests all 4,096 generator pairs and Fock columns.

The [independent replay receipt](../results/direct_splitting_vector_spinor320_pure_k9n1_high_20261031/independent_audit.json) instead composes the two elementary Fock actions. It agrees with `W2` on every output cell for channels `4,5`. Each raw channel has support `63`; each exact `q²=36` projection has support `64`. At coordinates `(1,110)` and `(1,158)` their Gaussian determinant is

```text
294507001214655594825880334884877107200000.
```

The full polynomial series has odd radical degree at each recorded `s` order (`s0:r1`, `s1:r3`, `s2:r1` for channel `4`; `s0:r1` for channel `5`). Acting on `K9,N1` therefore stays in even radical parity. The nonzero minor is a rank-two witness in the complete two-dimensional high `N2` type-`16` slice, not a claim that the entire `K16,N2` is two-dimensional.

## Intrinsic consequence and limit

The old exact `N2` overlaps with the two `q²=36` high lines are `9/512` and `1/2048`. The bound `Fhat` factors through this projector; its scaling identity makes higher even radical degrees `s`-multiples of `N2`, while `K16,N0=0`. Thus the two strict outputs generate the complete old even-`N` odd-`16` image modulo `s`. Nakayama gives equality of these **integral image lattices**, not merely equality of pointwise null images. The separately [audited scalar unit](direct-splitting-vector-spinor320-pure01001-independent-audit-20261031.md) is `-277695/4` relative to the old scalar generator, so the scalar image lattices also agree.

The old nonzero incoming radical-charge map from odd `16` to the scalar line consequently survives in the strict pure-`01001` image fiber. The specified carrier has no null-supertranslation and Spin(9)-equivariant quotient onto physical `44+84|128` in either constraint branch. This does not exclude another parent, a changed gauge or equation quotient, a global superfield splitting, or an off-shell action.
