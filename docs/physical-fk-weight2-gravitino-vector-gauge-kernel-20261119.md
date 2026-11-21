# Physical F/K: complete local gravitino vector-gauge solve

Date: 19 November 2026. Scope: the homogeneous local gravitino extraction maps in the relative dual-spinor source convention, with independent (H_{320},Psi) and the matched vector gauge lift. This is not the full physical equation complex.

## Ten maps, four nonzero descended curls

The [Eq. (25) test](physical-fk-hook-quotient-and-gravitino-gate-20261119.md) excluded that fixed extraction with arbitrary homogeneous Lorentz two-form compensation in this vector trial. The replacement space has exact dimension ten at gravitino weight two: seven (D^2 H), two (p H), and one (DPsi). Thirty-one equivariant Clifford contractions were generated. Projected coefficient sketches select the full (7+2+1) basis over both 65,521 and 65,537. This separates the exterior (D^2), explicit momentum, and independent scalar source blocks.

The device tested the curl (q_0psi_1-q_1psi_0) for all eleven parameters, all 32 output spinor coordinates, and all appropriate formal PBW/momentum coefficients, **3,728,384 rows per column**. Here (q=ip/2) gives integer arithmetic; the scalar column is normalized with (i/2). The equivariant identity for the (01) bivector component implies the other components by spatial rotations and time-space boosts. A signed exact Gram has rank **6**, so the gauge-descending kernel has dimension **4**. None of these four lines is an identically zero curl on the full independent input: the polynomial Koszul identity would make it an output gradient of a weight-zero spinor extraction, and there is no such extraction from (H_{320}) or (Psi).

Use the displayed order of contraction IDs ((0,2,4,5,7,9,10,27,28,30)). The primitive integer kernel representatives are:

```text
(   5148,    -21,    60,  -249,    -4,    -35, 146,      0,      0,      0)
(-537480, -23261, -7781, 27360, 29271, -14289,   0, 588672,      0,      0)
( -37566,  -3472,    65,   369,  3597,  -1650,   0,      0, 294336,      0)
( -53748,  -2275,  -727,  2736,  2949,  -1407,   0,      0,      0, 588672)
```

## Exact old gravitino gauge response

The variation of a survivor is a polynomial gradient, not merely zero after one momentum evaluation. The spinor parameter at this weight is unique up to scale, (sum_b(Gamma_b C) DXi^b). An independently implemented Weyl-contraction check gives the coefficients ((0, 64753920, 5886720, 6475392)) on the four primitive vectors, in the normalization (psi(11KXi)_a=q_achi). The check includes diagonal timelike and spacelike rows, a mixed row, and an off-gradient zero control. Thus the induced component gradient has rank **one** as a map on extraction coefficients, while a **three-dimensional** subspace kills the vector source gauge even before the curl. The (DX_{[2]},DX_{[5]}) inventory can account for at most two of the four nonzero curls. This does not test physical helicity retention, the supersymmetry relative factors, or Euler descent.

## The independently specified leading four-form problem remains

There is precisely one homogeneous local vector gauge map into (D H)'s dual space, one vector-to-scale (p) map, and no vector-to-scale (D^2) map, at the stated leading weights. Once the nonzero metric diffeomorphism is fixed, the scale coefficient must be the one previously tested: changing its ratio leaves a nonzero conformal Riemann response. Consequently **every nonzero metric-compatible vector lift in this free matched category** is proportional to the tested vector lift. The [weight-three four-form test](physical-fk-vector-hook-closed-fourform-gate-20261119.md) therefore excludes a nonzero closed curvature for the whole specified leading vector-lift class, not just for one choice of its normalization. Higher weights, changed source representations or source gauge rules, and physical on-shell constraints are not covered by that no-go.

This leaves a real distinction: the gravitino curl can be repaired at the gauge gate by changing its extraction, but a leading physical four-form cannot be recovered by choosing a different coefficient of that same vector lift. Full (F), physical (K), the physical 77-column solve, and the survivor comparison remain open.

## Reproduction

The RTX 4090 gauge and Gram pass took **0.13 seconds wall time**, excluding build, input generation and verification. Gauge repeats and memcheck, racecheck and synccheck outputs match byte-for-byte. A changed PBW crossing sign breaks exact kernel identities. The scalar Gram diagonal is independently (2cdot 11cdot 32=704). The [receipt](../results/fk_eq40_20261031/weight2-gravitino-vector-gauge-kernel.json) binds the contraction source, GPU output and exact replay. Verify with `python3 scripts/fk/seal_weight2_gravitino_gate.py`.
Receipt SHA-256: `58d13c6fb7dc30178d9f2939a9abfe7c5597cdcf78f88e83fe0b5572428cb827`.
