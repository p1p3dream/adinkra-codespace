# Physical F/K: curvature and descendant tests on the eleven exact lifts

19 November 2026. Scope: the [eleven first-order gauge lifts](physical-fk-first-local-hook-gauge-20261119.md) of the literal lower-spinor Eq. (25) metric and the two Eq. (40) hooks. The earlier dual-spinor vector trial is not used as the gauge table.

## The frozen gravitino and the previous replacement space fail

The frozen Eq. (25) gravitino curl has rank 11 on the eleven lifts, even using just formal coefficients of the descending triple (D_{23}D_3D_0). The eleven-by-eleven Gaussian minor has determinant ((358873050,776200837)) mod (1073741783), after clearing row denominators. The assembled target curl and direct Eq. (29) anholonomy agree on 58,080 coefficient cells in this test. No exterior-derivative contribution from the scale can change this witness: the scale entries of these lifts are exactly (-p_b/9), and hence contribute only to the (p^2D) curl band. The independent Lorentz two-form is zero in the frozen representative. This does not exclude changing the section or the extraction.

The previously retained ten weight-two replacement contractions were also evaluated as literal coefficient maps on these lifts. At the single curl component (01), the exact GPU Gram on 3,728,384 formal rows has rank **10**. No nonzero combination of those ten specified maps passes. The earlier four-dimensional curl kernel belonged to the different relative spinor gauge trial. No claim of completeness for all possible new gravitino extractions is needed for this exclusion.

## One higher-weight closed four-form descends, but fails the frozen descendant relation

The eight previous weight-three potential contractions were applied to the same exact gauge lifts. The device covers 1,945,482 formal rows on each of the two target four-form representatives (0123) and (1234). The two Gram matrices have ranks 6 and 5; their sum has rank 6. In contraction-ID order ((0,3,4,6,51,53,54,56)), an exact joint basis is

```text
( 0,   0,   0, 0, 1, 0,    0,   0)
(66, -77, -11, 0, 0, 0, -352, 864)
```

The first vector is the preexisting exact potential (q\wedge B_2) and gives zero curvature. The second gives a nonzero closed four-form. On (H=0), its independent scalar-source term is nonzero: the raw (Gamma_{123}C) exterior coefficient at (D_1D_0) is (-2), before the common scalar normalization.

Testing these two target components covers the full four-form under spatial rotations, with no boost assumption. The contracted tensors are built from the fixed spatial metric, the spatial Clifford generators, their invariant charge form, and exterior products. The explicit eleven-lift table is the sum of a diagonal Kronecker term and a two-Clifford product; its additional signs use only the time versus spatial split. Both terms commute with spatial rotation transport. The device staging verifies the pointwise signed-permutation table and the commutation identities of all 45 spin rotation generators with the time gamma and charge. Signed spatial permutations of determinant +1 carry the two tested components to all 120 time-containing and 210 all-spatial components. For each representative, every formal momentum and PBW coefficient in its support is included.

This positive descent result does **not** make the candidate physical. The scalar part of the unique nonzero curvature line fails the pinned linearized (D F_4) image test. On an independent scalar input with (H=0), the coefficient (p_0D_{16}D_1D_0) gives an eight-entry descendant tensor. Applying the exact 1,760-column gravitino-curl left inverse and re-emitting it leaves **282 nonzero residual coordinates**. No adjustment by the exact-potential line changes that tensor. Thus these eight potentials contain no nonzero curvature that both descends under this (K) and obeys the unchanged descendant relation as an off-shell polynomial identity. An altered off-shell descendant relation, different source, or new operator space remains open.

## Receipts

The [device and exact rank receipt](../results/fk_eq40_20261031/physical-certified-lift-curvature-replays-20261119/certificate.json) has SHA-256 `6df0d261957a8192c4ebf38c4f5c9617c79dc877136208c2611f450422e59e81`. All three device runs agree byte for byte under normal replay, memcheck, racecheck, and synccheck. The separate [descendant receipt](../results/fk_eq40_20261031/physical-certified-lift-curvature-replays-20261119/fourform-scalar-descendant-mismatch.json) records the eight entries and the exact image-gate error. These results do not complete physical (F), the target quotient, or the equation-complex comparison.
