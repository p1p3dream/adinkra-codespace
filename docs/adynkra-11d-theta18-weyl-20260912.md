# Two-derivative theta-18 Weyl comparison

September 12, 2026.

## Result and scope

The full determining-sector verifier passes 3,596,544 modular checks,
zero residuals, full memcheck and synccheck, and two identical ordinary
replays. The ordinary pair took 1.072 seconds including file IO.
The independent frozen check passes 1,024 new sources without refitting.
The receipt is `results/scalar_theta18_weyl_v1/report.json`.

This is the fixed constrained comparison with two derivative indices,
not a full off-shell supergravity formulation or irreducibility theorem.

## Explicit polynomial identity

TH19BAS1 supplies twenty-eight primitive degree-six fermion seeds Ai.
Define Wi=P540 Alt14(Q_R Ai)/di using the top-coordinate divisors
recorded in the sealed TH18TOP1 export. The only Wi used here have
(d0,d1,d2)=(1080,2160,2160). They have polynomial degree seven.
The independent target descends from T19=(3/32) F_C with twelve active
omissions, so T18=(9/8) F_C. Its divisor remains one.

```
BEE = 31472774 W0 - 122501825 W1 - 99117027 W2
c = 17376467328000
R_fe = BEE E_e E_f
R_fe | C = c p_f p_e T18
F2 = 8/(9c) SymTr0(R)
```

All B0, BE, and BL coefficients vanish. Composition acts right to left.
There are no inverse momenta and every denominator is constant.
The canonical frozen vector has four groups of 28 coefficients and c:
`results/scalar_theta18_two_derivative_probe_v1/family1_order1_report.json.fit.bin`.
The degree-nine ambient map has two additional derivatives relative to
the degree-seven physical curvature comparison.

## Globality, arithmetic, and independent controls

The source is Lambda^14 S. There are 227,480 r<=2 source elements,
of which 218,400 have r=2. A degree-nine output has boost weight r+2,
while the dressed Weyl maximum is four. Thus r>=3 vanishes. On r=2,
the 36 off-diagonal and eight independent diagonal transverse Weyl
coordinates determine the target. Their exact gamma-mask support is
part of the checked catalog. The null-boost support lemma proves that
these coordinates and sources exhaust the constrained fibre identity.
Covariance propagates the result throughout the punctured complex null
cone; no unsaturated-origin conclusion is claimed.

Six distinct GPU-verified primes have product greater than 2^177.
Frozen coefficients are gated below 2^118. With 28 signed-32 seed
coefficients, E weight sum at most 392, L at most 321860, and EE at
most 153664, each integer residual satisfies

```
28 * 2^118 * 2^31 * (1 + 392 + 321860 + 153664)
+ 2^149 < 2^174.
```

Therefore the modular zero check is a deterministic integer identity.
Signed-64 modular products and action accumulators are bounded safely.
All four families are supported; zero families skip precombination work.

The target mutation detects 422,016 coefficients. Independent exterior
controls check 68,208 E terms. All 348 direct uncompressed L controls
agree, with 271 detecting removal of its one-body term. The final
identity itself does not use L, so its L mutation count is correctly
zero. The independent frozen check detects 1,979 target mutations.
The fitting ranks are 3,3,3 at each recorded rank-check prime.

Every final kernel is checked to use zero shared memory. Full-source
sanitizer replays supplement unique-slot and atomic write ownership.
All mathematical arithmetic is GPU-resident; the CPU performs
compilation, orchestration, IO, serialization, and integrity hashing.
