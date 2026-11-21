# Rank-120 three-form and gravitino Ward gate: export audit

**Superseded for the three-form.** The archived level-16 `00100`
highest seeds were subsequently located, joined to a complete lowering
recipe, and passed the ambient rank-120 gauge Ward and transverse-rank
test. See `actual-image-a3-ambient-ward-positive-20261031.md`. The
missing-export analysis below remains relevant to the theta17
gravitino, and the three-form still lacks `M_sigma/N_old` source
membership. It should not be read as the current three-form status.

## Decision

The saved data do not yet define the five-column Ward matrices. No exact
rank or solution of those matrices is asserted. The missing input is not
the rank-120 filter: its normalized `A` matrix at a unit nonnull momentum
is exported in the `OMEGAPB1` PBW payload and consumed by
`cuda/scalar_120_quotient_preflight_v1.cu` and
`cuda/scalar_120_trace_gauge_v2.cu`. The missing input is the **complete,
normalized covariant source embeddings** of the two `00100` copies at
theta16 and the two `00001` plus one `10001` copies at theta17.

The validated scalar inventory gives those multiplicities, not their
coordinate maps. The existing reduced theta16/theta17 source libraries
export restricted exterior operators and weight-sector catalogs. They
do not export maps from all 165 three-form or all 352 vector-spinor
coordinates into the ordinary scalar source. The metric PBW and trace
producers export the metric and scalar embeddings only. The nearby
three-form and gravitino receipts concern different source/target
complexes, as documented in `actual-image-a3-psi-gate-20261031.md`.

## Minimal export needed for the Ward calculation

At the same unit nonnull momentum and Clifford convention as `OMEGAPB1`,
export five sparse rational column families:

```
J_A[2][165]       in Lambda^16 S32,
J_psi[3][352]    in Lambda^17 S32.
```

The first two families must span the two Lorentz `00100` isotypic
copies. For the fermion, two families are the gamma-trace `00001`
channels and one is the gamma-traceless `10001` channel. Each map needs
an exact highest-weight certificate, a full Lorentz-intertwining check,
an independence/rank check, and a pinned field-to-operator convention.
An inventory multiplicity or one highest vector is insufficient.

For three-form gauge input use all 55 independent two-form parameters
under `delta A=p wedge lambda2`. Ten are gauge-for-gauge zero at
`p=e0`; the other 45 must be checked. For gravitino use all 32 spinor
parameters under `delta psi=p tensor epsilon`. Export the five image
families after applying `Fhat120`, or their full sparse residual columns,
without using modular zero as an exact Ward identity. The Ward matrices
have two and three coefficient columns respectively. Compute rational
kernels and nonzero-minor upper bounds, with a mutated sign control.

`Fhat120` is independent of the source sign branch, so this **bare** Ward
kernel is common to both branches. The subsequent source-membership
checks are not: for every surviving combination test `M_plus`,
`M_minus`, and `N_old` on the full input family. The source operators are
specified by prior polynomial formulas, but no reusable five-family
action payload is saved. A source correction, if needed, is a new
bounded family with explicit momentum degree and cannot be inferred
from the metric trace correction.

If a Ward kernel is zero, stop the corresponding undressed family.
If nonzero, test source membership before image rank. Only then evaluate
all 120 and 320 gauge-quotient coordinates at generic nonnull momentum.
None of these steps compares the intrinsic generic-null physical socle;
that requires a separate fiber map and the new primitive socle preimage.

No GPU calculation was launched for an undefined matrix.
