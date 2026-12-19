# The count-five antisymmetric 36 survives all first-normal choices

**Result.** At fixed \(z\) and normal differential \(D\), none of the 19 allowed first-normal vector freedoms can remove the missing 36 from the [null-field readout](p05_full32_cartan_enlarged_null_field_rotations-20261203.md). No new field or gauge slot is introduced.

In the count-four vector sector, the genuine Cartan dimensions in ghosts zero, one and two are 2, 21 and 53. The [sealed first-normal family](p05_full32_cartan_rotation_gauge_second_order-20261203.md) has incoming rank 34 and full kernel dimension 19 in ghost two. The new check constructs the ghost-one basis, with exact bidegrees 12 and 9, on the dense orbit. It verifies the rational stabilizer equations and records a nonzero rational 19-minor of its differential. The image is contained in the 19-dimensional kernel, so equality follows and \(H^2=0\) in this sector.

For any allowed change \(u\mapsto u+K\), write \(K=d_0a\). Anticommutation \(Dd_0+d_0D=0\) gives \(DK=-d_0Da\). Since the corrected rotation \(N'\) and the compact projection commute with \(d_0\),
\[
 P_{36}N'D(u+K)-P_{36}N'Du=-d_0P_{36}N'Da.
\]
Thus all choices give the same class, and the already sealed nonboundary persists. This only concerns the specified affine family and the fixed readout, not arbitrary changes of \(z\), the normal, the gauge complex, or the field content.

[Receipt](p05_full32_cartan_vector_first_normal_robustness-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_vector_first_normal_robustness.py).
