# Compensated frame extraction and scalar obstruction

Date: 2026-10-31. This is a bounded decision for the original 11D physical F/K route. No source-identified physical `A_3` extraction has been obtained.

## Source-grounded extraction available now

[Gates and Nishino, hep-th/0101037v4](https://arxiv.org/abs/hep-th/0101037), Eq. (1)/(24), decomposes the spinorial-frame matrix `Delta` into Clifford p-form channels. Eq. (25) gives the vector-spinor frame coefficient from `D Delta` and `D Psi`. The paper calls the p=2 holonomy a Lorentz compensator and pure gauge after Eq. (40), while leaving scalar `Psi` and `H_alpha^a` as independent true variables. Hence there is a source-fixed **algebraic compensation**, distinct from an arbitrary fitted section:

```text
psi_comp = psi_raw^Eq25 - Eq25(inject_p2(D Psi_[2])).
```

The subtraction is the explicit p=2 term of the source Clifford expansion. It makes `psi_comp` independent of that derivative-Lorentz coordinate by construction. It is not, by itself, a source claim that `psi_comp` is the physical component gravitino. The previous `p2-descent-obstruction.md` shows why some compensation is necessary: p=2 to raw frame is surjective, and the unquotiented raw frame fails the trial component curl even when `H_hat=0`.

## Exact bounded gate

`scripts/fk/p2_compensated_scalar_gate.py` adds independent p=2 coordinate 0 to the source-derived Eq. (25) frame of the gamma-traceless antisymmetric `H_hat` second-jet canary and subtracts exactly the same source p=2 contribution. All 352 frame coordinates return to the H-only frame. The trial component-law curls agree on all 330 four-form cells for each of `p=e0,e2` and `epsilon=e0,e16`. This is a p=2 descent check for one coordinate, not a universal physical-field certificate.

The same source leaves an **independent scalar first jet**. With `H_hat=0`, `D_0 Psi=1`, and p=2 zero, `P40(H_hat)=Q P40(H_hat)=0`. The Eq. (25) scalar term remains in `psi_comp`. Under the declared trial law `3 epsilon-bar Gamma_[ab psi_c]`, at `p=e0`, `epsilon=e16`, its four-form curl has four nonzero cells; the first, `(0,1,2,3)`, is exactly `-3i/32`. This is an exact obstruction to an unconditional joint identity with `A_3=c P40(H_hat)` and this p2-compensated Eq. (25) frame for every independent scalar source jet. It does not say the physical scalar may be set to zero, that the Eq. (25) frame is physical, or that the physical `A_3` cannot contain scalar-derived terms.

The receipt is `p2-compensated-scalar-gate.json`, SHA-256 `d1ace9b1e48aacab2bca165c13bb431843c8ef5767f7a0f8fff5f057a51151fd`; the pinned Majorana payload SHA-256 is `9e93baf58e60ccd9b4e2be2eab2ca722a03c770dfabacb6619056ae901ce2044`. Arithmetic is exact `Q(i)`, with no GPU use.

## Missing physical map

The primary source's Table 1 names `Psi_[3]` a **spinorial-frame holonomy**. Its Eq. (40) fixes a conventional projection from `D H`, not a physical component `A_3`. Table 3 defines the gauge-independent geometric superfields `W`, `X_[2]`, `X_[5]`, and `J`, but does not print a component super-three-form potential map from `(H_hat,Psi)` or a relative normalization to the graviton and gravitino. Its discussion immediately after the proposed current equations explicitly says the earlier `X_[5]` analysis did not relate that tensor to conventional on-shell field strengths. The independent physical [Becker et al. component law, arXiv:2101.11671](https://arxiv.org/abs/2101.11671), Eqs. (1.1)-(1.3), fixes `G_4=dC_3` and relative component normalizations, but extracts `C_3` from a different `4+7` prepotential system. It supplies a target benchmark, not the missing `(H_hat,Psi)->A_3` dictionary.

The exact missing operator is a source/gauge-compatible `E_A(H_hat,Psi,...)` with a specified physical `E_psi` and frame map in one real/Fourier convention, such that

```text
d E_A K_source = 0,
E_psi K_p2 = 0 modulo the specified component gauge,
d(Q_epsilon E_A - 3 epsilon-bar Gamma_[2 E_psi]) = 0,
```

alongside the frame and flux supersymmetry laws. `E_A=c P40` plus raw or p2-compensated Eq. (25) is excluded in the tested full independent-variable categories. The scalar-only witness shows why setting `Psi=0` before defining the source class is not a harmless gauge choice. A scalar-derived `E_A`, another physical gravitino extraction, or an independent super-three-form remains possible. No physical `F`, target `K`, or irreducibility claim follows.
