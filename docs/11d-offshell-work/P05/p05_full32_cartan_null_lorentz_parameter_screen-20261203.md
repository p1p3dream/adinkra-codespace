# The selected parameter readout has a scalar null Lorentz obstruction

**Result.** Acting with the corrected null rotations on the actual added vector parameter \(z_{\rm rot}\) produces a **nonboundary scalar** at ghost two, radical count one. The symmetric traceless \(44\) and the antisymmetric \(36\) of the same literal output are both boundaries. The scalar result obstructs an equivariant descent that preserves this relative parameter readout. It does not negate the [pinned pullback gauge closure](p05_full32_cartan_pinned_pullback_audit-20261203.md) or exclude a different Lorentz-covariant construction.

## Literal action on the vector parameter

Bind \(z_{\rm rot}\) to the actual [rotation connecting cycle](p05_full32_cartan_null_rotation_obstruction-20261203.md) and the sealed coefficients in the [first-trait receipt](p05_full32_cartan_rotation_gauge_first_normal-20261203.json). The nine null rotations lower the radical count from two to one. Their corrected versions remove the left-active \(S R\) term and retain the right-Clifford term. This subtraction does not change the parameter cohomology class: the literal \(Rz_{\rm rot}\) is exact, by the count-one cleanup equations for both the [trace](p05_full32_cartan_omega_trace_length_one-20261203.md) and [traceless](p05_full32_cartan_omega_traceless_full_trait-20261203.md) projections.

At the dense Cartan orbit point, evaluate the polynomial vector field of each rotation via its exact compact-plus-scaling tangent. Differentiating this **vector-valued** cochain includes its existing compact vector spectator action, in addition to the spin and exterior actions. Add the literal right-Clifford correction. The result \(N'_a z_b\) is closed and has 560 evaluated entries. Determine the invariant metric of the actual \(V^*\) basis by the compact Lie equations, and use its inverse to separate the scalar from the symmetric traceless component. The antisymmetric component is computed independently.

## Exact results in the three channels

Ghost-one cochains are linear in the spinor. For the spectator \(V^*\otimes V^*\), construct the global linear maps at compact highest weight, lower to all sixteen spinor inputs in each bidegree, and verify every simple raising and lowering identity. The projected source dimensions match the independent Cartan character panels.

| Component | Rank of \(d_1\) | With literal rotated cycle | Decision |
|---|---:|---:|---|
| Scalar \(1\) | 1 | 2 | Nonboundary |
| Symmetric traceless \(44\) | 3 | 3 | Exact primitive |
| Antisymmetric \(36\) | 4 | 4 | Exact primitive |

The scalar \(2\times2\) augmented minor has determinant \(-5524332678783959040\). The checker verifies both other primitives on every evaluated coefficient. The antisymmetric result agrees with commutativity of the original null rotations, but the calculation does not rely on that argument.

The present relative parameter readout has only the vector and trace-spinor families at null. Neither supplies the nonboundary scalar class. A Cartan chain homotopy can modify this result only by a boundary. Thus the fixed parameter readout cannot be made equivariant even under the null rotations with no change in its relative content. A scalar partner or a different readout is a necessary change for this route; sufficiency, full Lorentz descent, and irreducibility remain separate questions.

[Replay checker](../../../scripts/offshell11/p05_full32_cartan_null_lorentz_parameter_screen.py) and [exact receipt](p05_full32_cartan_null_lorentz_parameter_screen-20261203.json).
