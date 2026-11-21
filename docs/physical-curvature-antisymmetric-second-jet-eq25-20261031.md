# Gamma-traceless antisymmetric second-jet Eq. (25) response

The saved operators compute the complete **p=1,3,4,5 conventional-compensator contribution** to Eq. (25) for an antisymmetric second-jet perturbation of the pinned 320-state `H_hat` canary. The exact receipt is `results/physical_curvature_antisymmetric_ddh_eq25_v2.json`; its generating test is `antisymmetric_second_jet_full_holonomy_eq25_receipt` in `src/eleven_dimensional_physical_curvature.rs`.

The source has `H[spinor=0,vector=0]=H[spinor=0,vector=1]=1`, the `H_0^0=H_1^0` canary in vector-first notation. The jet perturbation sets `DDH[0,16]=H` and `DDH[16,0]=-H`, with all other coordinates zero. The test explicitly checks the gamma trace of **each** nonzero `DDH` slice, yielding zero residual cells, and checks antisymmetry, also yielding zero residual cells. This perturbation can be added to a compatible symmetric jet without changing the frozen `{D,D}` anticommutator. It reproduces the previous `D_0 Psi_[123]=1/48` pivot.

The test applies the differentiated Eq. (40) solve, injects each resulting p-form derivative into `D Delta` through the saved Eq. (1)/(24) Clifford map, and evaluates the Eq. (25) fermionic vector frame. The p=2 Lorentz-gauge derivative and `D Psi` scale coordinate are set to zero.

| Degree | Nonzero solved coordinates | Nonzero `D Delta` coordinates | Nonzero Eq. (25) coordinates | Dropping degree changes total |
| --- | ---: | ---: | ---: | --- |
| 1 | 1 | 32 | 11 | yes |
| 3 | 9 | 42 | 11 | yes |
| 4 | 22 | 26 | 3 | yes |
| 5 | 30 | 18 | 3 | yes |

The recombined `D Delta` has 42 nonzero coordinates and the final frame has 11. Exact coefficient recombination passes, and four separate omission controls each change the final frame. The receipt includes every final rational-complex coefficient and SHA-256 digests for each degree response. Its file digest is `9e849301bd9c7c2ce8653a4e82913a4842f1a9ab70f2b2fe8e74dc2547688171`.

The earlier `v1` receipt remains a **formal raw-H control only**. Its single `H_0^0` coordinate violates the 320-state gamma-trace condition in two cells, so its numerical Eq. (25) response must not be promoted as a physical-source result.

Reproduce both controls with `cargo test --bin adinkra-codespace antisymmetric_second_jet_full_holonomy_eq25_receipt -- --nocapture`. The test passes and produces byte-identical receipts on repeated runs. This closes the narrow source-typing question: the four-degree response does not require a new operator. It does not identify a physical `Psi_alpha -> H_hat` map, identify `Psi_[3]` with the physical three-form, test a physical supersymmetry curl, or close the complete F/K gauge-curvature complex.
