# A unique first-derivative constrained gravitino source line

In the homogeneous Lorentz-equivariant scalar-source family of momentum
degree at most one, the gauge-descending source maps from the old 11D
gravitino into `C_sigma = ker M_sigma cap ker N_old` form exactly one line.
Its rank-120 curvature image retains the 288-dimensional transverse
gamma-traceless sector at generic nonnull momentum. It kills the
transverse gamma-trace 32. This is a partial component bridge, not a
32-charge chain map, generic-null physical128 identification, or
off-shell formulation.

## Complete bounded source family

The source grade is `theta degree - 2 momentum degree = 17`. At zero
momentum degree, theta17 supplies one `10001` and two `00001` maps. At
one momentum degree, theta19 supplies one symmetric `00001`, one
alternating `00001`, and two alternating `01001` maps. The two
alternating `01001` copies are constructed from the exact saved theta17
`01001` highest seeds by wedging with the invariant `L`. Their theta19
highest seeds are independent, have zero values under all five B5
raising checks, and have an exact rank-two minor 504. Every q1 source
term has the same combined grade as the q0 terms.

Write `K_1,K_2: 1408 -> Lambda^19 S32` for the two Spin(11)-equivariant
embeddings normalized to these theta19 highest seeds. Let `P_1408` be
the standard irreducible projection in `Lambda^2 V tensor S32`. The
surviving local source map is

```
S(p,psi) = (K_1 + 4 K_2) P_1408(p wedge psi).
```

This formula has one power of momentum, no inverse power of `p^2`, and
is strictly gauge-inert because `p wedge (p tensor epsilon)=0`.

At the reference nonnull `p=z`, the old quotient is the transverse
`V_10 tensor S32 = 144+ + 144- + 16+ + 16-`. The `P_1408` projection
kills both trace spinors. For the two transverse `144` highest inputs,
the exact abstract Clebsch calculations give

```
P_1408(z wedge (v1 tensor e0)) = +(2/9) Y_+,
P_1408(z wedge (v1 tensor e1)) = -(1/9) Y_-,
```

where `Y_+` and `Y_-` are the saved four-path and five-path PBW
lowerings of the abstract `01001` highest vector. Thus both GPU source
tests evaluate the **same** covariant coefficients `(1,4)`, with only
the fixed nonzero input scales differing. The theta19 field-to-D
reversal sign `(-1)^(19*18/2)=-1` is applied before PBW assembly.

## Exact source and image test

The `144+` and `144-` tests each cover 1,555,174 operator cells. For
each chirality, both individual source copies have zero `M_+` and
`M_-` residual, while `N_old` has 54,526 nonzero cells. Their first
`N_old` residual values are

```
144+: copy1  3,594,240, copy2  -898,560;
144-: copy1 -7,188,480, copy2 1,797,120.
```

Each second value is `-1/4` of the first. The exact combination
`copy1 + 4 copy2` has zero `M_+`, `M_-`, and `N_old` residual on **every**
tested cell in both chiralities. The individual nonzero `N_old` rows
give rank one in the two-copy family; the all-cell zero combination
proves its kernel is precisely the `(1,4)` line. Changing the second
coefficient to five restores 54,526 nonzero `N_old` cells in each
chirality.

The same surviving sources have nonzero `Fhat120` image on 2,927 cells
per chirality. Normal, replay, memcheck, and synccheck reports are
byte-identical for each chirality, and both sanitizers report zero
errors. The report and payload hashes are bound in
`psi-q1-01001-144-membership-v1/seal.json`, seal SHA-256
`27863e04bfd57087d290e8e0f68b251c02914b9b8b8c041875952dbe73384c02`.

## Uniqueness and generic nonnull rank

The earlier complete gauge-active Ward test leaves a two-dimensional
candidate kernel, but its exact `M_sigma/N_old` witness minors exclude
both generators and every nonzero linear combination. The alternating
sources vanish on gauge inputs, so they cannot cancel that obstruction.
The sole alternating `00001` source has nonzero `M_sigma` and `N_old`
response on the transverse trace `16+` highest. Both `01001` sources
vanish on that trace representation, so the `00001` coefficient must
also vanish. The two remaining `01001` columns have the rank-one
`N_old` system above. Hence `S` spans the **entire** constrained,
gauge-descending q<=1 source Hom space in this specified family.

Spin(10) equivariance carries the two highest-vector zero tests across
the respective irreducible `144+` and `144-` modules. The trace and
gauge subspaces are annihilated by the explicit projection and wedge.
Consequently `S` lands in both `C_+` and `C_-` for every old field at
`p=z`. The nonzero `Fhat120` image on each highest vector is injective
on each irreducible `144`. The chiralities are inequivalent, so their
images do not intersect. The rank on the old nonnull gauge quotient is
therefore exactly `144+144=288`.

The source map and saved `M_sigma`, `N_old`, and `Fhat120` operators are
polynomial and Lorentz-equivariant. Nonzero rescaling and complex
Lorentz covariance transport the reference tests across the nonnull
momentum locus; polynomial density extends the zero compositions to
all momentum. The rank conclusion is restricted to generic nonnull
momentum. The map does not retain the missing trace 32, and it does not
by itself establish a supersymmetry-compatible 175|288 complex, an
off-shell 175|320 completion, or null physical128 retention.
