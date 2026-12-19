# Coupled vector/four-form 320 parent: scalar-positive theta2 first lift

At fixed nonzero null momentum, consider the typed projected equation

```text
T330(U4) + P320 D Ua = 0,
```

with a four-form superfield `U4`, a vector superfield `Ua`, and the existing scalar reading `L330(U4)`. The calculation uses regular theta2 leading terms and theta4 first corrections. It is a **first-momentum-order witness**, not a complete superfield or off-shell formulation.

The vector derivative's spinor index must be converted into the covariant `W320` convention with the pinned charge matrix `C`. An earlier identity adapter was wrong: it gave joint theta4 rank 33, exceeding the exact Spin(9)-invariant target capacity 28. All theta2/vector results obtained with that adapter were withdrawn. The corrected adapter gives the following exact picture.

| Gate | Corrected result |
|---|---:|
| Vector theta2 leading channels | 3, exact rank 3 |
| Four-form theta2 leading rank | 8 of 10 |
| Joint theta2 leading rank | 8 of 13 |
| Joint theta2 kernel | 5 dimensions |
| Scalar rank on joint kernel | 1 |
| Four-form theta4 correction image | rank 25 |
| Vector theta4 correction image | rank 8 |
| Joint theta4 correction image | rank **28**, full invariant target |

The joint theta4 rank is 28 at two primes. A nonzero 28-by-28 minor modulo 65,521 gives the characteristic-zero lower bound, and the exact Spin(9) character gives the upper bound. The two images intersect in five dimensions. Unlike the wrong adapter, the corrected vector correction columns respond to the old scalar obstruction: four null-leg scalar columns have exact responses `-76032,-76032,-50688,-50688`, while four transverse columns have zero response to that particular dual. A direct row formula replays all eight responses and has eight off-selected positive controls.

An explicit exact witness starts from the old first theta2 kernel vector, with `L330=2112` and zero vector-leading coefficient. Its theta4 correction has **eight nonzero terms**, six four-form and two vector. The two vector terms are the equal null-leg scalar coefficients `-7/8` and `-7/8`. Their response to the old 26-row dual is `+133056`, exactly canceling that leading source's old defect `-133056`. More importantly, the saved rational correction solves **every real and imaginary projected target coordinate**: the producer's full residual is zero on 16,832 candidate coordinate keys, not only on the old dual. A separate integer-scaled forward assembly replays 3,830,336 raw records and finds zero residual on its 11,952 nonzero combined-image/defect keys. The different key counts reflect cancellation before the independent union is formed.

This establishes that the strict four-form first-lift obstruction does **not** survive this specified coupled-vector extension. It does not show that the vector parent survives second momentum order, retains a physical `Fhat` scalar in the constrained image, admits the required gauge quotient, splits the supermultiplet, or extends Einstein's field equations off shell. The next decisive computation is the theta6 second correction against the theta5 projected equation, followed by physical image and gauge tests if that lift survives.

Evidence: [corrected vector theta2 rank](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_theta2_leading_v2.json) SHA `1aa27f782e470f19adc99960fff855be02f2afe789709049015cf3007e388337`; [corrected joint theta2 kernel](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_theta2_joint_leading_v2.json) SHA `9ccff03d33cd2be9f04d2207da8798086b60dd9463aa272286a9dd8017ed4ed7`; [full theta4 rank](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_theta4_joint_rank_v1.json) SHA `90c0fe5ba646885c5b1ce5e09a1d4280c686b46f8f0faf292b69ea84531c67ef`; [corrected separator screen](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_theta4_old_separator_v2.json) SHA `d87ffdb751aa6fc137f09d489bbd988b1c7ca666a574bd4520e6d5734b62f3cb`; [direct row replay](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_theta4_old_separator_row_audit_v2.json) SHA `0ca32545a46684b96f4661ced10f7922793b18e005defa81cf63706d76cd19a2`; [exact 8-term full-coordinate witness](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_theta2_first_lift_witness_v1.json) SHA `cb41791040b05d0a432529aa71990aed3d370236b0ca3f041ab1c1d4d0ce16ae`; [independent integer forward replay](../results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_theta2_first_lift_independent_v1.json) SHA `538037cb860b21c9229b53fcfb4c2a2c7ab68a015cbfb0184bf0ce075fbc49c5`.
