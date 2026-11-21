# Obstruction to the unquotiented Eq. (40) plus Eq. (25) physical ansatz

Date: 2026-10-31. This is a bounded exact result for the original physical F/K route. It does not identify the Eq. (40) holonomy with the physical three-form.

## Source and tested category

[Gates and Nishino, hep-th/0101037v4](https://arxiv.org/abs/hep-th/0101037), Eq. (40), determines the holonomy `Psi_[3]` from `D H`; Eq. (25) gives the spinorial-frame vector-spinor from `D Delta` and the independent scalar derivative `D Psi`. The p=2 holonomy is the Lorentz compensator, explicitly described as pure gauge after Eq. (40). The executable source maps are `solve_conventional_compensators`, `inject_d_holonomy_form_into_d_delta`, and `apply_eq25_fermionic_frame` in `src/eleven_dimensional_physical_curvature.rs`. The conditional component comparison uses `bar epsilon=epsilon^T C_I`, lower `Gamma_ab`, cyclic weighted antisymmetrization, and `d=p wedge`, exactly as in `docs/physical-curvature-conditional-p40-eq25-curl-20261031.md`. Those are declared array conventions, not a source-fixed physical real/Fourier dictionary.

Set `H_hat=0`, leave one independent derivative-Lorentz p=2 coordinate nonzero, and set the scalar derivative to zero. Then `P40(H_hat)=0` and `Q P40(H_hat)=0` for every constant scalar `c`. The exported exact Eq. (25) basis `eq25-free-frame-basis.json`, SHA-256 `7177015d342a70cdf56915817929d32db8eeff1ce0853e73a5d0e5974060e8e8`, gives a nonzero frame response for p=2 coordinate 0. `scripts/fk/eq40_eq25_p2_descent_obstruction.py` curls its physical-law trial `3 epsilon-bar Gamma_[ab psi_c]` at `p=e0`, `epsilon=e16`. The exact nonzero four-form cells are

```text
(0,1,2,3) = -i/32
(0,1,4,5) = -i/32
(0,1,6,7) = -i/32
(0,1,8,9) = -i/32.
```

With the p=2 coordinate set to zero, all cells vanish. Negating that coordinate flips every displayed cell. The selected Eq. (25) column is independently reconstructed from its source formula `(i/32)(Gamma_a C)^(0,delta)(Gamma^0 Gamma^1)_delta^gamma`, including the time-index metric sign, and checked against the exported basis. The complete 330-cell comparison and input hashes are in `eq40-eq25-p2-descent-obstruction.json`, SHA-256 `95ebfb72962630fa08c86b91958052e51e0fae4b9667932ffddfde7454b0a552`.

Consequently there is **no identity** `c d(Q P40)=d(3 epsilon-bar Gamma_[2 psi_raw^Eq25])` on the full independent source-variable domain for any `c`, under the stated array/component-law convention. This is an exact gauge-orbit witness, not a failed numerical fit on one `H_hat` column. It rules out the unquotiented joint assignment `A_3=c P40` and `psi_phys=psi_raw^Eq25` as a source-wide physical component law.

There is also a linear descent obstruction stronger than this one four-form witness. The independent p=2 derivative-Lorentz response map

```text
R_2 : Q(i)^1760 -> Q(i)^352,       p2 jet -> raw Eq. (25) vector-spinor
```

has exact rank 352, established by the exported basis and independently certified by full rank modulo primes 65,521 and 65,519 in `docs/physical-curvature-conditional-eq25-free-span-20261031.md`. Therefore `R_2` is surjective over `Q(i)`. Any linear postprocessor `L` **depending only on the 352 raw frame coordinates** and required to annihilate every p=2 gauge shift obeys `L R_2=0`, hence `L=0`. A nonzero p=2-invariant physical gravitino extraction cannot be a frame-only linear projection. It must use additional source coordinates to cancel the gauge orbit, choose a gauge section, or change the formulation. This argument does not constrain a joint map that explicitly sees `p2` or other source fields.

## Required bridge and next exact solve

Let `S` denote all source jets and `K_2` the p=2 Lorentz orbit. The physical extraction must be a joint operator, not a name change:

```text
E_A : S -> Lambda^3 V,    E_psi : S -> V tensor Spinor,
d E_A K_2 = 0,            E_psi K_2 = 0 modulo a specified physical gauge,
d (Q_epsilon E_A - 3 epsilon-bar Gamma_[2 E_psi]) = 0.
```

For a candidate `E_A=c P40+dB_2`, the next smallest polynomial solve should introduce an explicit compensator coordinate `g_2` and seek `E_psi=psi_raw^Eq25-L_2(g_2)+X(H,Psi)` with typed polynomial coefficients. The p=2 equation forces `L_2 K_2=R_2`, not an arbitrary fit to a single jet. One can start with degree zero because `R_2` is a constant exact map, then test supersymmetry on the H-only and scalar-only source columns at two independent momenta. The independent scalar must not be discarded without a source argument. This requires the source transformation law of `g_2` and the physical real/Fourier dictionary before it becomes a physical extraction. No such source-fixed law or dictionary is presently identified. The prior formal p=2 span hit on one H perturbation is expected from surjectivity and is not evidence for a source-defined section.

The result does not exclude a physical three-form derived from a different operator, a compensating local-Lorentz section, a derivative-mixed extraction, or 11D off-shell supergravity. It does not complete `F`, identify target `K`, or prove irreducibility. No GPU job was used.
