# Existing sources and reuse boundaries

Paths below are relative to the repository root. They were inspected or checked for existence while preparing this handoff. Existence is not an independent replay of a result. File hashes must be captured by P00 before implementation relies on them.

## Rust implementation

| Existing file | Reuse | Boundary |
|---|---|---|
| `src/eleven_dimensional_majorana.rs` | `real_gamma_matrices`, `real_charge_conjugation`, basis-change maps | `ExactGaussian` uses fixed-width rational coefficients; do not assume arbitrary-precision safety |
| `src/eleven_dimensional_clifford.rs` | Euclidean Clifford/projector control | Euclidean weight basis differs from Lorentzian Majorana basis |
| `src/eleven_dimensional_free_complex.rs` | `graviton_complex`, `three_form_complex`, `gravitino_complex` | Evaluated momentum symbols, not the preferred polynomial carrier |
| `src/eleven_dimensional_target_equation_complex.rs` | `MomentumMonomial`, `ExactPolynomialMatrix`, `target_sector_complex` | Target gauge/curvature/Euler complex, not off-shell closure or parent extraction |
| `src/eleven_dimensional_superderivative_normal_form.rs` | `CanonicalSuperPolynomial`, `OrderedSuperderivativeMonomial`, `left_multiply_d` | Pinned algebra is `{D,D}=i(C Gamma)p`; must not mix with other factors/signs |
| `src/eleven_dimensional_linear_susy.rs` | `linear_susy_maps`, `verify_closure`; 128-by-128 physical blocks | Fixed nonzero null momentum, on-shell only |
| `src/eleven_dimensional_physical_k.rs` | `PhysicalKSpecification`, `validate_specification_file` | Deliberately rejects an unspecified physical target gauge map |
| `src/eleven_dimensional_complete_f.rs` | Geometry-level assembly, direct Riemann/gravitino branches | Complete physical F is not supplied merely by the implemented branches |
| `src/eleven_dimensional_complete_f_kernel.rs` | Candidate target-kernel machinery to inspect | Must bind complete F before calling its kernel physical K |

The crate is Rust edition 2024 and already depends on `num-bigint`, `num-rational`, `num-traits`, `serde`, `serde_json`, `sha2`, and `zstd`. No new algebra-system dependency is approved by this handoff. P01 must inventory available polynomial-module tooling before choosing an optional external backend.

## Existing polynomial component artifacts

Read `docs/adynkra-11d-component-closure-homotopies-20260912.md` first.

| Producer/runner | Result directory | Role |
|---|---|---|
| `cuda/component_susy_gauge_polynomial.cu`, `scripts/run_component_susy_gauge_polynomial.py` | `results/component_susy_gauge_polynomial_v1` | Full component supercharges and gauge compatibility |
| `cuda/component_susy_euler_polynomial.cu`, `scripts/run_component_susy_euler_polynomial.py` | `results/component_susy_euler_polynomial_v1` | Kinetic/Euler compatibility |
| `cuda/component_boson_closure_gauge_homotopy.cu`, `scripts/run_component_boson_closure_gauge_homotopy.py` | `results/component_boson_closure_gauge_homotopy_v1` | Bosonic closure is gauge-valued |
| `cuda/component_fermion_closure_euler_homotopy.cu`, `scripts/run_component_fermion_closure_euler_homotopy.py` | `results/component_fermion_closure_euler_homotopy_v1` | Fermionic closure is gauge plus Euler |
| `cuda/component_reducibility_closure_homotopy.cu`, `scripts/run_component_reducibility_closure_homotopy.py` | `results/component_reducibility_closure_homotopy_v1` | Additional reducibility data to audit, not automatic full-complex closure |
| `cuda/null_offshell_closure_defect.cu`, `scripts/run_null_offshell_defect.py` | `results/null_offshell_closure_defect_v1` | Null-fiber defect and frozen-block lower bounds |

Legacy runners are not read-only: they launch binaries, take a queue lock, and create result artifacts. Do not execute them during discovery. Some expect precompiled binaries. A historical `passed=true` can coexist with `prototype_only=true` and `new_suite_sealed=false`.

The fermion runner imports `results/h_spinor_1760_physical_join_v1/device_report.json.basis.bin`, `QGAUGEP1` and `EQSUSYP1` payloads and emits `FERMEUH1`. The CUDA layout has 231 actual bosons, a 232-entry padded boson dimension in some arrays, and 352 fermions. Padding is not a field. Raw C++ statistics structs are written into some payloads: parse explicit ABI layouts or produce a portable exporter, never guess offsets from the current host ABI.

## Established statements to reuse or audit

| Existing document/checkpoint | Consequence |
|---|---|
| `docs/adynkra-11d-local-versus-rational-splitting-20260911.md` | No nontrivial even polynomial-local SUSY projector on the unrestricted scalar module; this is indecomposability, not simplicity |
| `docs/adynkra-11d-finite-unconstrained-resolution-obstruction-20260912.md` | Excludes its specified finite thick category; constrained quotients and finite-component auxiliaries are not automatically excluded |
| `docs/adynkra-11d-physical-closure-and-auxiliary-defect-20260911.md` | Distinguishes physical null closure from the unextended component defect |
| `docs/adynkra-11d-smaller-graviton-two-constraint-proof-20260913.md` | Generic two-constraint equality and 4,206,821,376-dimensional orbit; not a global fiber theorem |
| `docs/constrained-construction-mixed991-obstruction-result-20260913.md` | Exact mixed-block witness against a frozen architecture |
| `docs/constrained-construction-20010-shared-centralizer-result-20260914.md` | Scalar commutant of a specified ten-arrow diagram, not the constrained quotient |
| `docs/constrained-construction-global-superspin-selector-theorem-v2-20260913.md` | Physical selector on the nonzero null cone |
| `docs/constrained-construction-global-superspin-origin-tor-interface-gate-20260913.md` | Missing actual-carrier presentation, selector lifts, and vertex calculations |
| `docs/constrained-construction-momentum-quartic-935-source-target-join-proof-20260914.md` | Finite normalization join, not global carrier or origin control |
| `results/adynkra_11d_complete_physical_f_construction.json` | Complete physical F remains false; physical three-form identification unresolved |
| `results/adynkra_11d_physical_k_determination_audit.json` | Physical K domain/formula/quotient remain unvalidated |

## Primary literature entry points

- [Scalar inventory and prepotential motivation](https://arxiv.org/abs/2002.08502). This motivates the target, not an existing off-shell construction.
- [Four off-shell supersymmetries in 11D](https://arxiv.org/abs/2101.11671). The partial-supersymmetry positive control has 201 auxiliary bosons and 56 auxiliary fermions, organized with reduced manifest symmetry. Use only its stated algebra, not a fictitious 32-charge extension.
- [Derived pure spinor equivalence](https://arxiv.org/abs/2205.14133). A categorical organization of multiplets and homotopies, not by itself a strict finite auxiliary realization.

Before importing an equation, bind its full source version, equation/page, index conventions, and an explicit conversion into the repository basis. Abstracts are sufficient for this inventory's scope statements, not for implementing transformation laws.
