# Exact first-order gauge kernel of Riemann and the two hooks

19 November 2026. Scope: the declared (H_{320}\oplus\Psi) source, the literal frozen lower-spinor Eq. (25) metric, and the complete Eq. (40) (X_2,X_5) projections. This is not the independent primal readout used in the running 77-column calculation and does not transfer a gauge result between spinor conventions.

## The joint kernel has dimension eleven

The [local order gate](physical-fk-local-scale-and-gauge-order-20261119.md) fixes the first possible gauge entries to (K_H^{(1)}) and (K_\Psi^{(2)}), with (w(D)=1,w(p)=2). The exact Riemann kernel at this order has dimension 528, including the independent metric-gradient registers.

Restrict the two literal hook maps to that 528-dimensional basis. A 10,240-row sample gives nonzero rank-517 minors at three primes. Every selected coefficient is a full post-projection output cell, with the ordered (D_dD_c) wedge and Clifford momentum parts kept separately. The minor entries and determinants were reconstructed independently. The sample kernel was lifted to eleven independent rational vectors, all of which solve every sampled row over the rationals. The projection to the eleven ordinary metric-gradient coordinates is the identity in the emitted basis.

The same vectors pass **every** hook row, not just the sample. After clearing each scalar normalization, the device checked all 11 candidates on 605 (X_2) rows and 5,082 (X_5) rows, each on all 496 ordered exterior pairs and all 11 formal momenta. This is 31,716,399 coefficient checks with signed exact integers, all zero. The signed accumulation bound is 82,944. Replay, memcheck, racecheck and synccheck reproduce the result byte for byte; a unit source-coefficient mutation makes both hooks nonzero. The full operand serialization independently reconstructs all 10,240 sampled rows and exactly the same rational basis.

The independent lower and upper bounds agree. Thus at the first allowed order, each metric gradient has exactly one lift preserving Riemann and both frozen hooks. There is no extra first-order kernel with zero metric gradient in this joint system.

## The conditional Eq. (40) holonomy four-form excludes all eleven lifts

Compose those eleven source variations with the Eq. (40) three-form holonomy potential and the independent polynomial Abelian curvature (p\wedge A_3). The restriction has exact rank 11: a nonzero 11-by-11 minor mod 1,073,741,783 has determinant 710,944,727 after clearing the stated row normalization. The witness uses actual coefficients with two ordered spinor derivatives and one momentum, not a momentum-point evaluation.

Consequently no nonzero first-order metric gauge lift preserves Riemann, (X_2,X_5), and that particular conditional four-form simultaneously. Rescaling that nonzero four-form cannot solve the problem. This does not establish that the holonomy potential is physical, rule out a different or higher-order physical four-form, or certify the gravitino and Euler parts. It fixes the eleven-dimensional input for those next tests.

## Reproduction

The exact [kernel and device receipt](../results/fk_eq40_20261031/physical-first-local-hook-rank-20261119/exact-full-hook-receipt.json) has SHA-256 `4813950cf2fc7c737a73b6404351b6b23d0d0471ea8ae2542801cb94205158ec`. To verify from the stored operands:

```sh
base=results/fk_eq40_20261031
python3 scripts/fk/seal_first_local_hook_gauge.py \
  "$base/physical-first-local-hook-rank-20261119" \
  "$base/physical-riemann-leading-local-kernel-20261119.json"
```

The [next restriction on these exact lifts](physical-fk-certified-lift-curvature-20261119.md) excludes the fixed gravitino curl and finds a higher-weight closed four-form that descends but fails the unchanged physical descendant test.
