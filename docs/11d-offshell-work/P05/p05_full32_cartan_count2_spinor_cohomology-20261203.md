# The radical-charge obstruction space is one spinor

**Result.** At the pinned nonzero null momentum and radical count two, the Spin(9) spinor occurs with multiplicity **one** in Cartan \(H^2\) after the active Clifford simple is removed. The neighboring differentials have exact ranks \(11\) and \(11\) on cochain dimensions \(13\to23\to13\). This identifies the target of the possible radical-charge leakage from the physical ideal lift. It does not decide the leakage itself.

## Equivariant evaluation and exact ranks

Use the [dense Cartan orbit](p05_full32_cartan_count5_cohomology-20261203.md) through \(e_0+e_{24}\). To select the spinor isotype, tensor the evaluation value with the self-dual compact spinor \(U\) and take the invariant multiplicity. Its Lie action is the sum of the same active spin lift and radical exterior action as before, plus the spinor action on this extra factor. The differential leaves the extra factor unchanged. The exact tangent rank of the mixed point is \(16\).

The stabilizer kernels have bidegree dimensions \((9,4)\) at ghost one and \((12,10,1)\) at ghost two. These agree with the independently counted [global cochains](p05_full32_cartan_radical_target-20261203.md). Injectivity of evaluation together with those equal dimensions shows that the entire kernels are genuine global cochain values. Each rational basis vector is checked against every stabilizer equation; modular pivoting selects the free coordinates but does not decide the differential ranks.

| Check | Exact rank | Selected minor |
|---|---:|---:|
| \(d_1\) | 11 | \(-1024\) |
| \(d_2\) | 11 | \(262144/729\) |
| \(d_1\) with one closed column adjoined | 12 | \(4096\) |

The checker verifies the square on all \(36\) source columns, and records the coordinates of the nonboundary in the ghost-two evaluation basis. Thus \(\dim\ker d_2=12\) and \(\dim H^2=1\) in the spinor multiplicity.

## What remains

The connecting map identifies this Cartan \(H^2\) with the relevant spinor multiplicity of ideal \(H^3\), since the two neighboring gravitational groups vanish there. The computed cycle is a generator of the obstruction space, not an evaluation of the actual radical variation. For that variation the test is still whether the literal \(z=\pi(w)+Rb\) from the [radical-target reduction](p05_full32_cartan_radical_target-20261203.md) is zero in this one-dimensional quotient. If appended to the actual \(d_1\) image, its rank is \(11\) for zero and \(12\) for nonzero.

Replay using the [checker](../../../scripts/offshell11/p05_full32_cartan_count2_spinor_cohomology.py). The [receipt](p05_full32_cartan_count2_spinor_cohomology-20261203.json) contains the exact ranks, three minors, and the nonboundary coordinates.
