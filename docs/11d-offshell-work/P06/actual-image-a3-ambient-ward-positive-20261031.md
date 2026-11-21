# Two exact three-form gauge descents into the ambient rank-120 image

## Result and category

The saved scalar-source highest-weight fixtures contain two independent
`00100` copies at theta16. Their exact archive seeds are
`level16_00100_highest_weight_kernel_{1,2}.i16le`. The second seed is
exactly the independently reconstructed `theta2` three-form highest
vector multiplied by the seventh divided power of the invariant
Lefschetz bivector. The first seed has support 410,860; the second has
support 6,864. The exact saved raising verifier checked 1,377,778 rows
per seed with zero residual. The new seed-join receipt fixes the
weight-basis ordering and an explicit independence witness.

These seeds define two Lorentz intertwiners

```
J_1, J_2: Lambda^3 V -> Lambda^16 S32.
```

The complete 165-coordinate PBW lowering recipe, shared by both seeds,
is `actual-image-a3-two-copy-lazy-pbw.json`. It uses 232 rational
lowering-word terms across 165 columns, maximum word depth 24. The
second embedding is also materialized in full: 2,236,330 nonzero
theta16 coefficients. Exact source/root checks cover all 1,650 simple
raising/lowering equations at theta2 and all 1,650 at theta16. An
independent decoder finds rank 165 for the theta2 map at two primes and
matches the full theta16 highest column to the separate divided-power
construction. The first copy is kept as a complete lazy exact map,
not a claimed 165-column materialized payload.

At nonnull `p=z` in the weight-zero vector direction, the stabilizer is
Spin(10). The old field decomposes as

```
Lambda^3 V = Lambda^3 W (120) + z wedge Lambda^2 W (45).
```

The second summand is precisely the image of the old three-form gauge
map `delta A=p wedge lambda2`; the ten parameter directions containing
`z` are gauge-for-gauge zero. The `45` has highest vector
`z wedge v1 wedge v2`. The `120` has highest vector
`v1 wedge v2 wedge v3`. Both are irreducible Spin(10) modules.

The new exact PBW experiment applies the normalized `A+660` rank-120
numerator to both source copies at these two highest vectors. On each
gauge-highest vector the raw source matrix is nonzero, with 820,208
and 32,768 nonzero matrix cells respectively, but both filtered images
are **exactly zero** across all 2,042,528 rectangular cells. On the
transverse highest vectors, both filtered images are nonzero. Their
two-column image rank is exactly two, with minor
`-1766375424000`. The separate image nonzero-cell counts are 2,276
and 548.

The filter and both source maps are Spin(10)-equivariant at `p=z`.
Therefore zero on the gauge highest proves zero on the entire
45-dimensional gauge image, not just one parameter. Nonzero transverse
highest proves each map injects the irreducible 120-dimensional
nonnull gauge quotient. The rank-two highest result proves the two
transverse copies have independent images. Lorentz covariance extends
these identities to the nonnull orbit, and polynomial density extends
the strict gauge Ward identity to all momentum, without dividing by
`p^2`. The transverse rank statement remains generic nonnull only.

This is an ambient result for `Fhat120(U)`. **Membership of either
three-form source map in `C_sigma=ker M_sigma intersect ker N_old` has
not been tested.** The reduced image-type argument used for the
physical socle does not prove that membership because the full scalar
source retains a right-regular Q factor. Consequently this result is
not yet a three-form bridge into `Fhat120(C_sigma)`. It is also not a
generic-null physical 84-class retention statement, off-shell closure,
or a full supergravity construction.

## Validation and remaining gate

The GPU assembled each source matrix by two independent exact methods,
then performed the rank-120 product. Matrix dimensions were bounded to
2,042,528 gauge cells and 1,639,960 transverse cells. The checked
product bounds fit signed 64-bit; the final two-column rank comparison
used exact host 128-bit minors. Normal, memcheck, synccheck and replay
reports are byte-identical for each mode, with zero sanitizer errors.
Changing one coefficient of the second gauge source creates 86 nonzero
filtered cells and rank one, so the zero result detects a local input
mutation. The seal is
`rank120-a3-ward-v2/seal.json`, SHA256
`c62157fc55d5d98a78c369442571eb28f5061fb37491e7b200f73d90b8f6ccd7`.

The next bounded gate is source membership. At `p=z`, apply the **actual**
`M_plus`, `M_minus`, and `N_old` operators to both highest vectors of
the 120 and 45 source summands. Spin(10) covariance then covers all
165 field coordinates. A surviving coefficient subspace can be
crossed with the already certified rank-two transverse image. A
negative source-membership result would exclude only these undressed
theta16 copies, not derivative corrections. The gravitino map and
intrinsic null-fiber physical comparison remain separate.
