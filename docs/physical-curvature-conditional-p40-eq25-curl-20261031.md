# Conditional P40/Eq. (25) supersymmetry-curl test

The comparison tests the **joint hypothesis** `A_3=c P40(H_hat)` and `psi_a=psi_a^Eq25(H_hat)` on the pinned gamma-traceless antisymmetric second-jet perturbation. Neither field identification is established by the source. The independent scalar, p=2 derivative Lorentz gauge, additional compensators, and physical reality adapter are held at the tested zero/real branch.

The input is the verified `H[spinor=0,vector=0]=H[spinor=0,vector=1]=1` perturbation with `DDH[0,16]=H`, `DDH[16,0]=-H`. The Eq. (25) frame comes from `results/physical_curvature_antisymmetric_ddh_eq25_v2.json`. The comparison script independently evaluates the differentiated Eq. (40) three-form and checks all its coordinates against the Rust receipt before comparing curls.

The convention is explicit: `epsilon` is the basis spinor `e_0` or `e_16`; `bar epsilon=epsilon^T C_I` in the frozen real Majorana basis; `Gamma_ab=Gamma_[a Gamma_b]` uses `Gamma_a=eta_aa Gamma^a`; `3 bar epsilon Gamma_[ab psi_c]` means the cyclic sum with weighted brackets; and `d=p wedge` uses ordered unit-weight signs. The common Fourier phase is omitted and can be absorbed into complex `c`. At theta zero, `Q_epsilon` is evaluated as the corresponding `D_epsilon` on the source jet.

The pivot `(0,1,2,3)` at `p=e0`, `epsilon=e0` determines `c=921/70-5i/16`. Every one of the 330 four-form cells then agrees at `p=e0` for `epsilon=e0`; `epsilon=e16` is zero on both sides and is therefore not an independent nonzero confirmation. At the independent momentum `p=e2`, the same `c` fails:

| Momentum | Epsilon | Nonzero left | Nonzero right | Nonzero residual cells | First residual |
| --- | --- | ---: | ---: | ---: | --- |
| `e0` | `e0` | 4 | 4 | 0 | none |
| `e0` | `e16` | 0 | 0 | 0 | none |
| `e2` | `e0` | 6 | 6 | 3 | `(0,2,4,5): -727/672+i/96` |
| `e2` | `e16` | 1 | 1 | 1 | `(0,1,2,10): 1123/4480+11i/768` |

The second-momentum probe applies the same free antisymmetric perturbation, which can be added to a momentum-appropriate symmetric jet without altering the normal-form anticommutator. The mismatch excludes this **specific joint assignment and zero-section convention** as a momentum-uniform component law. It does not exclude another physical three-form extraction, a corrected gravitino extraction, nonzero scalar or Lorentz-gauge contributions, or a different real-structure adapter. In particular it is not a failure of an established physical supersymmetry identity.

Reproduce with `python3 scripts/fk/conditional_eq25_p40_curl.py`. The exact 1,320-cell receipt is `results/fk_eq40_20261031/conditional-eq25-p40-curl.json`, SHA-256 `8364eb5735ad8f55ae244b5ef296571304aca07a39057e041b019ba8391391f0`.
