# The enlarged null-field readout misses an antisymmetric 36

**Result.** The selected enlarged field readout is not stable under null rotations. The literal count-five antisymmetric 36 of \(N'\omega_v\) is nonboundary and has no matching field in that readout. The scalar and traceless symmetric channels do pass. This excludes the fixed readout, not all completions or all Lorentz lifts.

The calculation reconstructs the actual scalar and vector torsion generators from their sealed coefficients. It applies the corrected null rotation, with the spectator action in the vector input, and tests the result in Cartan ghost three. Genuine incoming cochains come from the compact characters and exact stabilizer constraints on the dense orbit. Passing channels have explicit rational primitives with equality checked on every evaluated coordinate.

| Rotated input | Count | Component | Result |
|---|---:|---:|---|
| \(\omega_s\) | 4 | 9 | Exact; primitive with 8,285 entries |
| \(\omega_v\) | 5 | 1 | \(\tfrac19\omega_s\) plus boundary; primitive with 2,762 entries |
| \(\omega_v\) | 5 | 36 | Nonboundary; exact rank rises from 102 to 103 |
| \(\omega_v\) | 5 | 44 | Exact; primitive with 86,742 entries |

The scalar coefficient was solved from the field columns, independently of the parameter coefficient.

For the 36, the genuine ghost-two source has dimension 145. The previous differential has a 43-minor equal to 14,751 modulo 65,521, so \(d^2=0\) bounds the characteristic-zero incoming rank by \(145-43=102\). Appending the literal output gives a 103-minor equal to 63,492 at the same good prime. These two minors give the characteristic-zero nonboundary, not only a modular rank increase. Both recorded determinants were independently evaluated from the saved matrices.

Restoring the removed active-times-radical term does not cancel the 36. On the scalar and vector generators it gives active descendants of existing spinor fields modulo genuine boundaries, by the sealed single-charge identities. The [active-term receipt](p05_full32_cartan_enlarged_null_field_active_term-20261203.json) binds the nonzero coefficient arrays. No spinor-descendant closure is inferred after the failure on the generators, and no bracket, kinetic or full Lorentz claim is changed.

[Exact receipt](p05_full32_cartan_enlarged_null_field_rotations-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_enlarged_null_field_rotations.py).
