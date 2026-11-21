# The theta12 strict-parent scalar channel is excluded

The exact Spin(9) character of the theta10 scalar target has **17 invariant copies** by radical grade:

| Radical grade | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Scalar copies | 0 | 1 | 1 | 2 | 2 | 5 | 2 | 2 | 1 | 1 | 0 |

The endpoints have no scalar copy. Every nonempty grade now has a characteristic-zero obstruction for a **regular theta12-leading construction in the strict four-form-330 `P320 D` parent at fixed nonzero null momentum**. Grades 1 through 7 and 9 fail a necessary first-momentum-order gate. Grade 8 has a genuine exact first-order scalar witness, but its complete grade-six second-momentum-order gate has an exact scalar-row identity. In each case a selected necessary equation set already forces the scalar coordinate to zero, so adding later equations cannot restore it. Spin(9) averaging extends the invariant calculation to arbitrary regular sources while preserving a scalar reading.

| Grade | Copies | First excluded at | Scoped certificate |
|---|---:|---|---|
| 1 | 1 | First momentum order | [grade-one proof](direct-splitting-fourform330-320-theta12-j1-first-lift-no-scalar-20261101.md) SHA `64d192e0f10feedb738c86a90cdde2c7fee0fea7b6c91e26c71b4fd618cae8c4` |
| 2 | 1 | First momentum order | [grade-two proof](direct-splitting-fourform330-320-theta12-j2-first-lift-no-scalar-20261101.md) SHA `59199b3e4ab27898e4cc83b4461be3273fd6e9fe27da9884e6e5ab9c5a6a6224` |
| 3 | 2 | First momentum order | [grade-three proof](direct-splitting-fourform330-320-theta12-j3-first-lift-no-scalars-20261102.md) SHA `e0115c22364aa1c41c047aecf794c9ab173559e4327a0c7ee42962b4b9521c0a` |
| 4 | 2 | First momentum order | [grade-four proof](direct-splitting-fourform330-320-theta12-j4-first-lift-no-scalars-20261102.md) SHA `4f992e384098f19b2e533f65a6b0a720099aadba13e2e760d7fcba922af49966` |
| 5 | 5 | First momentum order | [grade-five proof](direct-splitting-fourform330-320-theta12-j5-first-lift-no-scalars-20261102.md) SHA `9dfd74003e47cd61013b9dec16d0d865721d7130e9c9bfb235f85c4defcc8b0e` |
| 6 | 2 | First momentum order | [grade-six proof](direct-splitting-fourform330-320-theta12-j6-first-lift-no-scalars-20261102.md) SHA `5c5ae231bf037a36075c61647908b13b5f016562195ec04f13ca8b968968d1f4` |
| 7 | 2 | First momentum order | [grade-seven proof](direct-splitting-fourform330-320-theta12-j7-first-lift-no-scalars-20261102.md) SHA `0a38e9cdcca37ff6328658d3ab5c025d9c06ef398c1969d9153872237af6fdfe` |
| 8 | 1 | Second momentum order | [grade-eight proof](direct-splitting-fourform330-320-theta12-j8-second-order-j6-no-scalar-20261102.md) SHA `efb6847b96a7688a4b3fa5b6a91f4ceea4df85335260be1c2703ae9fd0f07649` |
| 9 | 1 | First momentum order | [grade-nine proof](direct-splitting-fourform330-320-theta12-j9-first-lift-no-scalar-20261102.md) SHA `f961dcee4dbc1661cfaab25f2f712bb203c787bd9536bf25a69a9b4d47bb5c36` |

The [all-grade character certificate](../results/direct_splitting_fourform330_d1_20261031/theta12_theta10_scalar_all_grade_character_v1.json) SHA `d19c61f6e48033b914767e8dc6af9a8ee1288ca879fb6f2fe42cc125a340514a` verifies the multiplicities and the empty endpoints. The grade-eight [exact second-order identity](../results/direct_splitting_fourform330_d1_20261031/theta12_j8_second_j6_full_exact_compact_v1.json) SHA `9644c3b3e8f9103288f2b181e9e9939d3404d81d6a19754f257f4d406a35e9c1` and [independent blockwise replay](../results/direct_splitting_fourform330_d1_20261031/theta12_j8_second_j6_full_independent_v1.json) SHA `1647a43494b2c628525a963e8e7fba7f76798dfe4dd9c3b5b690362e7aee6e7f` close the sole first-order survivor.

The [machine-readable all-grade binder](../results/direct_splitting_fourform330_d1_20261031/theta12_all_scalar_strict_parent_binder_v1.json) SHA `76e227bd0e4e2fc25fedaaaa76b1040f9c042471f024e0f87607093519218bc5` checks the 17-copy character count, nine exact per-grade residual flags, and nine separate replay flags while pinning every receipt hash.

**Scope.** This is a complete no-scalar result for the specified regular strict parent and null-momentum category, not a universal nonexistence theorem for common parents. A changed parent, compensator, intrinsic curvature term, singular momentum dependence, or different locality class is not covered. The result does not construct the physical gauge quotient, prove SUSY irreducibility, or extend Einstein's field equations off shell. It instead supplies a precise exclusion that directs the next construction search away from this scalar channel under these assumptions.
