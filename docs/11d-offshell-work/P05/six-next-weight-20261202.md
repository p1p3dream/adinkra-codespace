# Which untested part of the tilted orbit carries a gravitino?

The [finite-tilt charge check](p05_omega_finite_tilt_charges-20261202.md) finishes the comparison of the eight reduced arrows on weight +2. The polynomial identities hold before imposing the null equation, whereas the anticommutator identities for the reduced fields hold on waves modulo the actual gauge. In particular the reported rank-seven fermionic defect at a nonnull momentum prohibits interpreting these reduced arrows as an off-shell algebra. Keeping all harmonic auxiliaries is a different field space.

## Recompute the larger orbit by stabilizer weight

On the fixed (1,7) tilt, the unbroken SU(2) assigns weights (+1,0,-1) to (z1,z2,z3). Partition the original six and conjugate six seeds by |weight| before acting with the eight transported physical charges, which commute with this SU(2). This repeats the [104|104 orbit calculation](six-hyper-and-first-transverse-coupling-20261202.md) independently for each subset. The charge images are explicitly reduced back into each final span. With both signs included the results are:

| Absolute weight | Bosons | Fermions | Rank of external spin-3/2 projection on the fermion span |
|---|---:|---:|---:|
| 2 | 16 | 16 | 0 |
| 1 | 64 | 64 | 16 |
| 0 | 24 | 24 | 0 |

The signed weight +1 therefore contributes 32|32. Over the complete orbit the SU(2) multiplicities per parity are eight triplets, 32 doublets, and 16 singlets: 3×8+2×32+16=104. The weight-zero total includes the middle weights of the eight triplets. This is not a count of new auxiliary fields.

The spin test uses ordinary physical representatives at the reference null momentum in the same rotation transport. On the external spatial directions 2,3,4 it projects psi_i onto its gamma-traceless vector-spinor part, psi_i − gamma_i sum_j(gamma_j psi_j)/3. Those directions are transverse for the entire tilt, and the momentum rotation commutes with this Spin(3). The test has rank 16 on the combined doublet weights, and zero on both other bins; conjugation gives rank eight on weight +1 alone. This measures physical spin-3/2 components, not a gauge choice or a count of 16 independent gravitino fields. With maps equivariant under the external Spin(3), copies of the previously used spin-1/2 matter fermions cannot by themselves reproduce this projection. The chosen momentum supplies no external angular momentum.

**Next construction gate:** take signed weight +1 first, not another extremal scalar example. At nonzero momentum the eleven-vector has seven neutral axes, two of weight +1, two of weight −1. This predicts 14 metric, 44 form, 88 vector-spinor field coordinates before gauge; diffeomorphism rank two, form gauge rank twelve (fourteen parameters minus two reducibilities), spinor gauge rank eight. Bind these to the literal component maps, and isolate a physical spin-3/2 column and its charge partners modulo that gauge before proposing a five-dimensional auxiliary formulation. A successful extremal weight does not supply a gravitino prepotential.

[Machine receipt](six-next-weight-20261202.json); [checker](../../../scripts/offshell11/p05_six_next_weight.py).

**Independent read-only review:** The reviewer found no counterexample under the stated covariance and archive premises. Stabilizer multiplicities and the external spin-3/2 projection are separate checks. The weight +1 inventory predicts a 44|80 off-shell field quotient before imposing Euler equations, not a closed multiplet; the physical 32|32 count refers to wave solutions modulo gauge.

**Bosonic target bound:** the [literal quadratic doublet restriction](six-weight-one-bosons-20261202.md) now gives the complete 58-column metric/form symbol, not just the count. Its 32 physical modes include two ordinary six-dimensional two-form gauge sectors. On the untilted slice the complete weight's Spin(3) character requires two gravitino-type modules in addition to vector and hyper sectors.
