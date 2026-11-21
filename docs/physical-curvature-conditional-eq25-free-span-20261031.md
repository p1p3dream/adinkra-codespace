# Eq. (25) scalar and p=2 coordinate span on the conditional curl

The previous zero-section comparison of `A_3=c P40(H_hat)` with `psi_a=psi_a^Eq25(H_hat)` failed at `p=e2`. This follow-up asks a narrower existence question: can the independent Eq. (25) `D Psi` scalar coordinates and the p=2 derivative-Lorentz coordinates be chosen, **once and identically at both tested momenta**, so one nonzero `c` closes the curls for `epsilon=e0,e16`?

`eq25_free_scalar_and_two_form_frame_basis_receipt` exports all 32 scalar and 1,760 p=2 coordinate columns through the existing `inject_d_holonomy_form_into_d_delta(2)` and `apply_eq25_fermionic_frame` operators. Every column is exact over `Q(i)`. The p=2 columns alone have exact rank **352 of 352** on the vector-spinor frame. This is a surjectivity statement in the formal coordinate category, not a claim that derivative Lorentz gauge is physical auxiliary content.

`scripts/fk/conditional_eq25_free_span.py` imposes the same frozen `bar epsilon=epsilon^T C_I`, lower `Gamma_ab`, cyclic weighted-antisymmetry, and `d=p wedge` conventions as the zero-section test. It takes the gamma-traceless second-jet `P40` and Eq. (25) receipts as fixed inputs. For `c=1`, the exact potential-equation ranks are:

| Momentum constraints | Equations after curl kernel | Rank | Augmented rank |
| --- | ---: | ---: | ---: |
| `p=e0` | 240 | 228 | 228 |
| `p=e2` | 240 | 212 | 212 |
| Shared `p=e0,e2` | 312 | 272 | 272 |

Thus each momentum separately and the shared-coefficient screen have a **span hit**. The counts `240`, `240` and `312` are potential coordinates after removing the common wedge kernel, not linearly independent equations; the exact ranks appear in the table. A constructive witness uses **zero scalar coordinates**, only 11 complex p=2 coordinates, and `c=1`. The corrected Eq. (25) frame has six nonzero rational coordinates. Direct substitution checks all 330 four-form cells in each of four `(momentum,epsilon)` cases, 1,320 cells total, with zero residual. Changing one fixed p=2 witness coefficient by `+1` without re-fitting produces 11 nonzero curl cells. The exact 11-coordinate witness and corrected frame are in `results/fk_eq40_20261031/conditional-eq25-free-span.json`. Its SHA-256 is `5c0c01f80b8e3b4c97c534aab1a56f6afee63d49fe579a1f9becf0211f58f21e`; the exported-basis SHA-256 is `7177015d342a70cdf56915817929d32db8eeff1ce0853e73a5d0e5974060e8e8`.

An independent exact review reproduced the p=2 frame rank `352` modulo primes `65,521` and `65,519`; since the target has only 352 rows, either nonzero full-rank minor proves rational surjectivity. It also reconstructed the six-entry corrected frame directly from the 11 exported witness columns. Every nonzero p=2 witness coefficient has an imaginary part. The witness therefore lives in the **formal** `Q(i)` coordinate category; it is not a certified real Majorana/Lorentz gauge section.

This result **limits the zero-section mismatch**, rather than proving a physical bridge. The scalar and p=2 variables come from independent source superfields. Choosing their first jets to repair one `H_hat` perturbation is a section ansatz, not a source-fixed operator identity. A single momentum-independent coefficient vector across the two Fourier modes is an additional constant-section restriction; the constructed witness happens to satisfy it. Complex `Q(i)` coefficients are allowed here without a physical reality restriction. The H-only zero section remains a valid counterexample to any unconditional identity that would have to hold for arbitrary independent scalar and p=2 source inputs. Neither `A_3=P40` nor `psi=Eq25` is source-identified as the physical component extraction.

Reproduce with `cargo test --bin adinkra-codespace eq25_free_scalar_and_two_form_frame_basis_receipt -- --nocapture` and `python3 scripts/fk/conditional_eq25_free_span.py`.
