# A homogeneous three-form bridge into the constrained rank-120 image

The old three-form field admits a nonzero, strictly gauge-descending local
map into the **actual constrained** rank-120 image at generic nonnull
momentum. This is a bounded construction result, not a null physical-state
identification or an off-shell supergravity formulation.

## Source maps and grading

Let `J_1,J_2: Lambda^3 V -> Lambda^16 S32` be the two exact saved `00100`
embeddings. In the scalar-source convention used by the current
`M_sigma,N_old` construction, a homogeneous source lift has

```
theta degree minus 2 times momentum degree = 16.
```

Thus its first derivative correction is **theta18**, not theta14. The
complete degree-one Lorentz Hom space is three-dimensional because

```
V tensor Lambda^3 V = Lambda^2 V (55) + Lambda^4 V (330) + hook (1430),
theta18 multiplicities:             0                 2              1.
```

The theta18 `00010` highest seeds, two copies, and `10100` highest seed,
one copy, are exact archived Hodge lifts from theta14. The saved level18
validation certifies their raising equations and lowering strings. The
two four-form maps use `p wedge A`; the hook map uses the exact projection

```
P_hook = I - (1/4) w* w - (1/9) c* c
```

on `V tensor Lambda^3 V`, with `w(v tensor A)=v wedge A` and
`c(v tensor A)=i_v A`. The projector has zero wedge and contraction on
both tested highest inputs. Short abstract PBW recipes, two lowering steps
for the four-form and 11 or three paths for the hook, were applied to the
saved theta18 highest seeds. The resulting payloads are bound in the seal.

Normalize the first four-form embedding `K_1` by mapping
`v1 wedge v2 wedge v3 wedge v4` to its saved theta18 seed. Define
`F_1(p,A)=-K_1(p wedge A)`, so at `p=z`, `A=v1 wedge v2 wedge v3`, its
source payload is `+F_4 F_3(seed)`. Define `F_2` analogously for the
second seed. Let `H(p,A)=4 K_H(P_hook(p tensor A))`, where `K_H` maps the
abstract hook highest vector to the saved theta18 `10100` seed. These
normalizations fix the same coefficients on the gauge and transverse
highest inputs. The exact field-to-D join includes reversal sign
`(-1)^(18*17/2)=-1` for every theta18 term; the GPU applies it explicitly.
All five source maps are polynomial, Lorentz-equivariant, and of the same
combined grade 16.

## Exact constrained-source system

At unit nonnull `p=z`, the old field decomposes as a Spin(10) gauge 45
plus a transverse 120. The two test inputs are their highest vectors,
`z wedge v1 wedge v2` and `v1 wedge v2 wedge v3`. The GPU assembled each
source matrix by independent PBW routes and applied the exact `M_+`,
`M_-`, and `N_old` factors on all relevant charge blocks.

With columns `(J_1,J_2,F_1,F_2,H)`, the source-membership matrix has exact
rank **3** for either sign. A common integer kernel basis is

```
S_1 = -5 J_1 -20 J_2 +14 F_1,
S_2 =  3 J_1 +12 J_2 + H.
```

The two combinations have zero residual on all 6,127,584 gauge and
4,919,880 transverse operator cells. The displayed exact witness rows in
the receipt have nonzero 3 by 3 minor `98478191856844800000` for each
sign. These give the upper and lower rank bounds without extrapolating
from modular rank. A coefficient mutation creates eight nonzero cells.

## Gauge descent and retained nonnull three-form

The exact normalized `Fhat120` image of `S_1` has **zero** gauge-highest
cells and **2,276 nonzero** transverse-highest cells. The latter image
is nonzero, and the transverse 120 is an irreducible Spin(10) module.
Consequently `Fhat120 S_1` is injective on the 120-dimensional old
three-form gauge quotient at the reference nonnull momentum. The result
lands in `Fhat120(C_+)` and `Fhat120(C_-)`, not merely in the ambient
`Fhat120(U)`. Independently, `F_1(p,p wedge lambda2)=0` identically,
and the two `J_i` satisfy the strict ambient three-form gauge Ward.

The second source combination is not a three-form gauge bridge:
`Fhat120 S_2` has 272 nonzero gauge-highest cells. Hence the gauge Ward
selects precisely the `S_1` line inside this two-dimensional constrained
source kernel. The two transverse images are independent at `p=z`, with
exact minor `10551149199360000`; the second is not gauge-descending.

The source maps and operators are polynomial and Lorentz-equivariant with
the same combined grading. As in the existing trace-inclusive metric
source-lift proof, scaling transports the unit nonnull identities to its
nonzero rescalings, complex Lorentz covariance covers the nonnull locus,
and polynomial density extends the zero source and gauge compositions to
all momentum. The **injectivity** conclusion is kept at generic nonnull
momentum. No inverse power of `p²` occurs in `S_1`.

This statement is unique only within the five-column homogeneous family
at derivative order at most one. It does not establish retention of the
physical generic-null 84, a compatible gravitino map, 32-charge
off-shell closure, an action, or irreducibility.

The four-mode source and image receipts are
`a3-q1-theta18-five-column-v1/seal.json` and
`a3-q1-theta18-image-v1/seal.json`.
