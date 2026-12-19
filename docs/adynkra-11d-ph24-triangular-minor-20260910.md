# Exact q2 graviton-sector exclusion from a highest-weight minor

Updated September 11, 2026.

## Declared object

Work over Q(i). Let W = S tensor exterior^13(S), using the same Chevalley
spinor basis and descending exterior-mask convention as the pinned source
streams. The target is the traceless symmetric tensor h of dimension 65.
Momentum has the physical lower-vector value p=(1,1,0,...,0), with the
previously calibrated vector-coordinate conversion.

For each recorded source highest tensor, let

```
J_c : M_lambda -> W
```

be its equivariant extension. The source stream is J_c applied to the
normalized highest vector of M_lambda. The content-bound source certificates
supply its exact highest-vector checks. This run revalidates every source
entry's order, degree, weight and residue lanes, but does not repeat the
complete historical raising calculation.

Let R_lambda(p): M_lambda -> h be the degree-correct, calibrated Sym2
reciprocal map. Define the 24-column family explicitly by

```
P_c(p) = R_lambda(p) G_lambda^(-1) J_c^T G_W.
```

No orthonormality of the full intermediate PBW frame is assumed. Here G_W=I:
the elementary spinor raising and lowering matrices are transposes, and the
induced ordered exterior basis has the corresponding unit contravariant
form. G_lambda is the contravariant Gram matrix in the saved intermediate
frame, normalized so its highest-vector norm is one.

This is a specified family of local operators. Conclusions below concern
these 24 coefficient parameters at this null momentum, not every parent,
an unrestricted off-shell category, or all momentum values.

## Why this is the correct adjoint, not a raw transpose

For a simple raising operator E and lowering operator F, the forms obey
`G E = F^T G`. Since J intertwines both E and F,

```
(G_lambda^-1 J^T G_W) E_W
  = E_lambda (G_lambda^-1 J^T G_W),
```

and similarly for F and the Cartan generators. Thus the displayed adjoint
is an intertwiner in the same representation category. It is not an
invariant Euclidean identification made separately in unrelated bases.

A nonorthogonal finite-dimensional device calibration verifies the inverse
Gram formula and rejects the naive transpose as a left inverse. That test
illustrates the algebraic formula; it does not certify every source
coefficient or replace the module argument.

## Why only highest vectors are needed for this minor

The highest-weight space of M_lambda is one-dimensional. Its Gram pairing
with other weight spaces vanishes, and its normalized Gram entry is one.
For a coordinate x of W having exactly weight lambda,

```
P_c(p)[x] = R_lambda(p)[highest] * J_c[highest, x].
```

The three nongauge intermediates, in descending dominance order, are:

| System | Label | Doubled orthogonal highest weight | Source columns |
| --- | --- | --- | ---: |
| 297 | 40000 | (8,0,0,0,0) | 3 |
| 296 | 21000 | (6,2,0,0,0) | 9 |
| 292 | 02000 | (4,4,0,0,0) | 8 |

Successive differences are the first simple root in these coordinates.
A lower member of this list has no weight equal to the highest weight of a
higher member. Hence selecting source coordinates of these three weights,
and ordering row and column groups as above, produces a block lower
triangular matrix. Entries below the diagonal may be nonzero and are not
computed or declared zero. Entries above it vanish by this weight argument.

For each diagonal group, choose one Riemann coordinate with nonzero
`R_lambda(p)[highest]`. The GPU reconstructs its exact Gaussian rational
coefficient from the reciprocal term and the actual saved target frame,
then compares it with all three physical-route residue lanes. In these
three cases precisely one reciprocal term contributes to the highest
intermediate and the selected pure momentum monomial.

The GPU selects a square source-coordinate minor of size 3, 9 or 8 and
re-reads its integer entries from the frozen source streams. A nonzero
modular determinant, at a prime not dividing any denominator, proves that
the corresponding rational determinant is nonzero. Three residue fields
are checked. Multiplication by the nonzero curvature coefficient preserves
this conclusion. Thus three successful diagonal minors give a nonzero
20-by-20 triangular minor without expanding the unneeded descendants.

## Derivative-raising contribution

For the 40000 group, choose a spinor alpha in 0..15 absent from I.
For the 21000 and 02000 groups, use alpha in 0..7 absent from I. The latter
choice is not guaranteed for an arbitrary mask: the GPU filters sampled
coordinates accordingly and still obtains full ranks 9 and 8.
In the descending PBW convention, the coefficient at row
`(alpha, I union {alpha})` in the derivative-raising contribution is

```
(-1)^(number of indices in I greater than alpha) * Fh P_c[I].
```

The GPU emits alpha, the degree-14 mask and this sign for every selected
row. Each diagonal minor only acquires a product of nonzero row signs.
This supplies a nonzero minor for Fh D_plus Ph_q2 as well.

These source and derivative-spinor indices remain in the Chevalley basis.
Converting them consistently by an invertible spinor basis change does not
alter rank. They must be converted explicitly before combining this result
with a Cartesian-spinor target-action archive.

## Both other blocks vanish on these witness rows

The decisive test uses source-weight bounds, not an assumed gamma
normalization. Write L1 for the first doubled orthogonal weight and L12
for the sum of the first two. Direct enumeration of the natural tensor
ambients on the GPU gives these upper bounds:

| Representation | L1 | L12 |
| --- | ---: | ---: |
| V | 2 | 2 |
| Sym2(V), including h | 4 | 4 |
| V tensor S, including the gravitino | 3 | 4 |
| Sym1(V) tensor h | 6 | 6 |
| Sym2(V) tensor gravitino | 7 | 8 |

For a q2 gravitino operator `Sym2(V) tensor W14 -> gravitino`, an input
coordinate above the last line's source bounds cannot contribute at any
momentum. This follows equally from weight conservation and the lower
bounds -4 of the momentum weights. A subsequent target-Q operation cannot
turn a zero source column into a nonzero one.

For q1 Ph, the corresponding source bound is 6 for both functionals.
A torsion term at a degree-14 source coordinate can only come from a
source degree-15 coordinate with one spinor added. That added spinor
changes L1 by at most one and L12 by at most two.

The selected rows obey:

| Diagonal group | Selected W14 weight | Smallest torsion-ancestor weight |
| --- | --- | --- |
| 40000, 3 rows | L1 = 9 > 7 | L1 >= 8 > 6 |
| 21000, 9 rows | L12 = 10 > 8 | L12 >= 8 > 6 |
| 02000, 8 rows | L12 = 10 > 8 | L12 >= 8 > 6 |

Thus every one of the 109 q2 gravitino columns and 14 q1 Ph torsion
columns vanishes on these rows. No missing coefficient stream has been
filled with zero: these are representation-theoretic zero statements
covering the entire relevant operator spaces. The GPU checks the selected
weights and enumerates the ambient bounds.

A separate null-half weight diagnostic checks vector versus dual momentum
conventions. The component vector has weight -e1 while the functional is
nonzero on +e1. An earlier wrong-half interpretation is retained as a
rejected diagnostic. **The exclusion above does not depend on that
interpretation or on a null-half gamma argument.**

## Kernel and limits

The scalar channel and three two-form channels were already proved
curvature-zero at the selected null momentum, for every source descendant.
They are source-manifest ordinals 0, 2, 8 and 13. Fh commutes with the
source derivative at fixed momentum, so their derivative-raising
contributions vanish too.

The three minors passed, so rank is at least 20. Those four zero columns
bound rank by 20. Therefore, in the declared 24-parameter family,

```
rank(Fh Ph_q2) = rank(Fh D_plus Ph_q2) = 20,
kernel = span of source ordinals {0, 2, 8, 13}.
```

The numerical receipts and their source hashes determine whether the
minor hypotheses passed. This argument does not require an uncomputed
lower-triangular block to vanish.

## Consequence for the coupled equation

Consider the declared physical h/psi sector

```
Fh (D_plus Ph_q2 + D_minus Ph_q1 - Q_hpsi Ppsi_q2) = 0,
```

with widths 24+14+109=147. On the selected 20 rows, the last two blocks
are zero. Four Ph columns are gauge-zero, and the remaining 20 form a
block lower triangular matrix with the three invertible diagonal minors.

Consequently this **20-row restriction has rank exactly 20**, and every
solution of this 147-parameter sector must have zero coefficients on all
20 nongauge Ph q2 columns. Equivalently, its q2 Ph curvature is zero at
the selected null momentum. The remaining Ph coefficient directions are
source ordinals 0, 2, 8 and 13.

The non-gauge ordinals forced to zero are

```
40000: 63, 66, 67
21000: 37, 42, 47, 54, 56, 58, 60, 62, 65
02000: 9, 14, 17, 18, 19, 33, 38, 43
```

Entries in the Ph blocks below the diagonal remain unexpanded. They do
not weaken the conclusion: first solve the 40000 rows, then the 21000
rows, then the 02000 rows. Each earlier group is already zero when it
could enter a later group. The product-of-diagonal-minors certificate
avoids any assumption about those entries.

A literal 3-by-147 rational matrix is emitted for the first group, where
all other columns are provably zero. For all 20 rows, the artifact is a
factorized triangular certificate, not a fabricated dense matrix with
zero lower-triangular blocks.

The rank of the full differential on all rows is not computed. This does
not exclude other momentum grades, derivative weights, additional target
representations or physical sections, constrained/quotient parents,
nonlocal operators, or a different supersymmetry equation. The direct
unconstrained-spinor category and the typed adjoint convention above are
part of the result. It is not an irreducibility theorem and is not a
universal nonexistence theorem for 11D supergravity prepotentials.

## Replay

- Kernel: `cuda/q2_ph24_highest_minor.cu`.
- Content-binding runner: `scripts/run_q2_ph24_highest_minor.py`.
- Results: `results/q2_ph24_highest_minor_v1/report.json` and per-system JSON.
- All coefficient validation, sampling, rational curvature reconstruction,
  elimination, determinant calculation and sign arithmetic run on GPU.
- CPU work is input integrity, metadata, scheduling, compilation and I/O.
- Duplicate-column mutations must reduce each block rank by one.
- CUDA-event trials compare sampling blocks of 128, 256 and 512 threads.
  These timings do not establish globally maximal GPU optimization.
