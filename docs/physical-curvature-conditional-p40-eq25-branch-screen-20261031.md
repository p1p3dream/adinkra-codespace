# Five-switch sensitivity screen for the conditional P40/Eq25 curl test

Date: 2026-10-31. This is an exact **convention sensitivity** screen, not an identification of the physical three-form or gravitino.

`scripts/fk/conditional_eq25_p40_branch_screen.py` reads the pinned gamma/charge payload and the already certified gamma-traceless antisymmetric second-jet Eq25 receipt. It uses the Rust-exported differentiated P40 three-form and Eq25 frame coefficients, calibrates one common complex scale at `p=e0`, `epsilon=e0`, four-form cell `(0,1,2,3)`, and compares all 330 four-form cells for `epsilon=e0,e16` at both `p=e0` and `p=e2`.

The five binary switches are:

1. `gamma_pair_lower`: use `Gamma_a Gamma_b` rather than `Gamma^a Gamma^b`, with the metric signs on both vector indices.
2. `frame_vector_lower`: multiply the stored Eq25 vector-spinor component by `eta_aa`, testing a possible raised-to-lowered frame-vector interpretation.
3. `p40_threeform_lower_from_upper`: multiply the P40 three-form by the product of its three metric signs, testing a possible raised-to-lowered holonomy-form interpretation.
4. `momentum_covector_lower`: multiply the selected momentum basis component by `eta_aa` before forming `p wedge A`.
5. `bilinear_order`: compare `C Gamma_[ab]` with `Gamma_[ab] C` as a diagnostic spinor-index placement.

The canonical branch of the earlier conditional receipt is `gamma_pair_lower=true` and the other three Boolean switches false, with `bilinear_order=C_Gamma`. Some other branches are **not** source-approved conventions; the screen asks whether an obvious index/sign rearrangement rescues the tested joint assignment. It does not assert that all 32 branches are equally physical.

Every branch matches all 330 cells at `p=e0`, `epsilon=e0` after fitting its scale. The `epsilon=e16` cell set at `p=e0` is zero on both sides and is not an independent nonzero confirmation. At `p=e2`, every branch has exactly three nonzero residual cells for `epsilon=e0` and one for `epsilon=e16`. Thus **zero of 32 screened branches** passes both momenta. For these single-axis momenta, the covector/vector sign multiplies both sides of each curl by the same axis-dependent sign; it cannot repair the mismatch after the `e0` calibration. Other convention changes, especially a complete real/Fourier bridge or added field/gauge terms, are not screened.

The canonical branch reproduces the original conditional receipt's complex scale `921/70-5i/16`, all four residual counts `[0,0,3,1]`, and both stored first nonzero holdout coefficients. A changed `+1` P40 pivot coefficient with the original scale frozen leaves exact residual `-921/70+5i/16`. This detects the mutation rather than re-fitting it away.

The new receipt is `results/fk_eq40_20261031/convention-branch-screen.json`, SHA-256 `9f5750ff48a5b84e028ca9c042737d5c7779deb1a92536c85fd329c7e8498b81`. Two ordinary executions produced identical bytes. Its 32 branches each report four exact 330-cell comparisons. No GPU job was run.

The conclusion remains deliberately narrow: on the tested scalar-zero and p=2 Lorentz-gauge-zero source section, the **joint** assignment `A_3=c P40(H_hat)` and `psi=Eq25 frame` fails to be momentum-uniform under these five switches. It does not falsify a physical supersymmetry identity, a different component extraction `E_A`, a corrected gravitino map, compensators, or the complete F/K construction. The same antisymmetric DDH perturbation is valid at both momenta because a momentum-specific symmetric normal-form jet can be added without changing this linear perturbation response.
