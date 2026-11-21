# Fixed-weight null-curvature and leading-channel bounds

September 11, 2026.

## Scope and conventions

These arguments concern a **direct unconstrained spinor parent**, Lorentz-equivariant
local polynomial PBW operators, a traceless symmetric graviton target of dimension
65, and a vector-spinor gravitino target contained in `V tensor S`. The engineering
weights remain `w_h=17`, `w_psi=18`.

At momentum order q the graviton source is

```
W_n = S tensor exterior^n(S),    n = 17 - 2q.
```

Weights below are doubled orthogonal B5 weights. Spinor weights have entries
`+1` or `-1`. The selected nonzero null momentum has vector weight `(-2,0,0,0,0)`.
The physical lower-vector momentum is `(1,1,0,...,0)`, the same convention as the
previous rank-20 certificate. Its dual evaluation functional must not be confused
with the vector itself.

The relevant equation at each q is

```
F_h (D_plus P_h[q] + D_minus P_h[q-1] - Q_hpsi P_psi[q]) = 0.
```

The preceding term is absent at q=0. `D_plus` creates one exterior spinor;
`D_minus` removes one and adds momentum. No additional target fermion is allowed
in this particular equation.

## 1. A finite null-curvature bound: q >= 5

Let `P(p): W_n -> h` be homogeneous of momentum degree q. Torus covariance implies
that at this momentum a source weight w can map only to graviton weight

```
w_h = w - (2q,0,0,0,0).
```

The complete 65-dimensional target frame has first-weight multiplicities

| First weight | -4 | -2 | 0 | 2 | 4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Multiplicity | 1 | 9 | 45 | 9 | 1 |

The ten negative-first-weight states contain a factor of the null momentum and
are pure gauge. The full curvature matrix annihilates them exactly. Its rank is
55, so these ten states exhaust its kernel in this traceless target. In particular,
nonzero curvature requires a target first weight at least zero, hence a source
first weight at least `2q`.

There are sixteen positive-first and sixteen negative-first spinor states.
Consequently the maximum first weight in `W_n` is exactly

```
1 + min(n,32-n).
```

For q=5,6,7,8 the exterior degrees are 7,5,3,1, so the source maxima are 8,6,4,2.
The required minima are 10,12,14,16. They do not overlap. Therefore

```
F_h(p) P_h[q](p) = 0    for every permitted P_h[q], q=5,6,7,8.
```

Orders above eight do not occur at engineering weight seventeen. This is a finite
bound for this fixed-weight null-curvature question, not a regularity theorem for
arbitrary engineering weights.

### Device certificate

`results/ph_null_bound_v1/report.json` binds the complete target frame and sources.
The device reconstructs all 65 states, verifies their weights and traces, evaluates
all 3,025 Riemann coordinates, and obtains frame rank 65 and curvature rank 55 in
three exact quadratic finite fields. All three primes are 3 modulo 4.

The ten zero columns are checked as exact Gaussian integers, not inferred from
modular zero. Nonzero minors certify the lower rank bounds in characteristic zero;
the exact zero columns give the matching upper bound. Target coefficients are
bounded before acceptance so the physical contractions cannot overflow i64.
Adding a unit curvature to each forbidden column produces ten detected failures.
The entire run is repeated and compared, excluding only timing fields.

## 2. Leading channels can be tested without expanding their source embeddings

The leading Cartan channels in `Sym^q(V) tensor h` are:

| Type | B5 label | Highest weight, first two entries |
| --- | --- | --- |
| A | `(q+2,0,0,0,0)` | `(2q+4,0)` |
| B | `(q,1,0,0,0)` | `(2q+2,2)` |
| C | `(q-2,2,0,0,0)` | `(2q,4)` |

Type B starts at q=1 and C at q=2. Only channels present in the frozen inventory
are used. Each selected target Hom space has multiplicity one.

### Nonzero target maps

Explicit equivariant contraction models avoid a large Clebsch expansion. Choose
orthogonal isotropic vectors x,y of weights e1,e2 with `p dot x != 0` and
`p dot y = 0`. Highest vectors for A,B,C lie respectively in

```
Sym^(q+2)(V):                    x^(q+2)
Sym^q(V) tensor exterior^2(V):  x^q tensor (x wedge y)
Sym^(q-2)(V) tensor (exterior^2(V))^2:
                                x^(q-2) tensor (x wedge y)^2.
```

Contract q slots with p, leave two symmetric output indices, and project the
output to its traceless part. The highest outputs are nonzero scalar multiples
of `x^2`, `x sym y`, `y^2`, respectively, times `(p dot x)^q`. Their curvatures at
the chosen p are nonzero. The device evaluates all three highest outputs through
the physical curvature formula. Since the target Hom spaces are one dimensional,
these models differ from any other nonzero normalization only by a nonzero scalar.

### Why the other terms cannot cancel these rows

For type A use creation spinors with positive first weight. The resulting source
rows have first weight `2q+5`. But the gravitino source, contained in
`Sym^q(V) tensor V tensor S`, has first weight at most `2q+3`. Every possible
torsion ancestor has first weight at least `2q+4`, while the preceding graviton
source has maximum `2q+2`.

For B and C use the eight spinors positive in both first coordinates. The created
row has first-two-weight sum `2q+6`. The corresponding gravitino bound is `2q+4`.
Every torsion ancestor has sum at least `2q+4`, above the preceding graviton bound
`2q+2`. Thus the entire gravitino and preceding-torsion blocks vanish on these rows.

### Joint exterior creation is injective on the required highest vectors

For a set T of exterior basis states, the joint kernel of all maps
`v -> e_alpha wedge v`, alpha in T, consists precisely of vectors whose exterior
factor contains every state of T. This is a coordinate-wise statement, so it also
holds with the free spinor factor present.

For A, T consists of all sixteen positive-first states. If n<16 it cannot be
saturated. At q=0, n=17, saturation would give first weight 14 or 16, not the
required highest weight 4. Thus creation is injective on all A highest spaces used.

For B,C, saturation fills all eight `(++)` states. Split the other exterior states
into k states of type `(+-)` and the negative-first sector. Write f=+1 or -1 for
the first weight of the free spinor. A saturated vector of highest weight lambda
must satisfy

```
lambda_1 = 16 - n + 2k + f.
```

Consider the positive short-root operator E_e2. On a saturated vector its action
on an exterior `(+-)` state is zero: the destination `(++)` is already occupied.
It annihilates the filled `(++)` states as well. Its remaining action is exactly
the raising operator of an auxiliary sl2 on the negative-first exterior sector
and the free spinor. The spectator `(+-)` sector and f are preserved.

The auxiliary Cartan eigenvalue is

```
h_eff = lambda_2 - 8 + k.
```

For every admissible k,f in the seven B,C cases below, this is strictly negative.
A finite-dimensional sl2 representation has no nonzero highest vector of negative
Cartan weight. More directly, with F=E^T and `[E,F]=H`, an E-annihilated vector v
would satisfy `h_eff ||v||^2 = ||Fv||^2`, impossible when h_eff<0.

The auxiliary lowering operator is **not** the restriction of the full lowering
operator on the saturated sector. It acts only on the active factors just
specified. The raising operators do agree there, which is all the argument needs.
Every full B5 highest vector is annihilated by E_e2. Therefore no nonzero such
highest vector can be in the joint creation kernel.

The device constructs E_e2 from nested commutators of the five simple Chevalley
spinor raising matrices. It verifies the second-bit transitions, unit magnitudes,
and `[E,E^T]=H` on all 32 spinor states. It also checks all admissible occupancy
blocks and rejects deliberately nonnegative auxiliary-weight controls.

### From injectivity to coefficient exclusion

A linear combination of independent source embeddings gives a highest vector
v in `W_n`. For a fixed creation spinor, on input coordinates of weight lambda
its highest-output curvature is a nonzero scalar times the corresponding
coordinates of `e_alpha wedge v`. The other two blocks are zero by the weight
bounds above. Hence the equation makes every selected creation of v zero.
Injectivity forces v=0, and therefore all its multiplicity coefficients vanish.

Process A,B,C in descending dominance order. The runner checks that no remaining
intermediate has a weight equal to the selected highest weight. Higher channels
have already been forced zero. No uncomputed lower block is silently set to zero.

## 3. Inventory-bound outcome and remaining work

| q | All Ph coefficients | Leading coefficients forced zero | Lower channels not settled here |
| --- | ---: | ---: | ---: |
| 0 | 2 | 2 | 0 |
| 1 | 14 | 11 | 3 |
| 2 | 24 | 20 | 4 |
| 3 | 31 | 19 | 12 |
| 4 | 30 | 8 | 22 |
| 5 through 8 | 31 total | Not a coefficient-zero claim | All have zero null curvature |

The q2 line independently reproduces the scope of the earlier 20-column exclusion
by a highest-vector argument rather than another source-minor expansion. Its four
remaining channels already have separate null-curvature-zero certificates.

The new device and inventory receipts are in `results/ph_leading_bound_v1/`.
Counts refer to the pinned representation inventory. The proofs, rather than
character counts alone, establish the map and creation properties used here.

The lower-channel quotient was subsequently classified in the same session, as
follows. The raw lower widths in this table are not physical survivor counts.

## 4. The remainder has at most eight scalar null-curvature combinations

For an intermediate with highest weight lambda, every source weight has first
coordinate at most lambda_1. The argument of section 1 therefore gives the
stronger channel-level test

```
lambda_1 < 2q  =>  F_h(p) R_lambda(p) = 0 on the whole intermediate.
```

After the leading channels are removed, every remaining channel passes this
zero test except `(q,0,0,0,0)` at q=1,3,4. These are the symmetric traceless
rank-q representations. Their maximal-first-weight space is one dimensional,
spanned by `x^q`. It is a scalar under the transverse Spin(9). Only this space
can contribute nonzero null curvature. Thus the target null-curvature image
of each source copy has dimension at most one and is transverse-scalar.

An explicit nonzero representative is obtained by contracting q-1 source indices
with p to obtain v, and setting

```
h_ab = 11(p_a v_b + p_b v_a) - 2 eta_ab (p dot v).
F_h(h) = -2 (p dot v) F_h(eta).
```

The first term is pure gauge, and the displayed h is trace-free in eleven
dimensions. On the highest source `v=x(p dot x)^(q-1)`, so its null curvature
is nonzero.

At q=3 and q=4 the target Hom multiplicity is two. A second, independent map
is p-squared times the type-A map at momentum order q-2, with the same source
intermediate. It is a nonzero polynomial map but has zero null curvature.
Together with the nonzero representative above, these two maps exhaust the
two-dimensional Hom space. Its null-curvature rank is one. At q=1 the Hom
space already has dimension one.

| q | Intermediate | Source copies | Target Hom multiplicity | Scalar curvature combinations |
| --- | --- | ---: | ---: | ---: |
| 1 | 10000 | 3 | 1 | 3 |
| 3 | 30000 | 2 | 2 | 2 |
| 4 | 40000 | 3 | 2 | 3 |

This classifies all 132 inventoried Ph coefficients:

- 60 leading coefficients are forced zero by the h/psi equation.
- 64 dimensions have zero null curvature, including 31 at q>=5.
- At most 8 combinations remain, all in the same transverse-scalar target profile.

These eight are **not established solutions** of the remaining coupled equations.
The change of basis from the frozen Hom tables to the scalar and p-squared maps
has not been computed. Neither omission affects the target-image obstruction.

## 5. Scoped physical spin-two obstruction

Use transverse indices i,j=2,...,10. At the selected momentum,

```
F_(0i|0j) = h_ij.
TT(F)_ij = F_(0i|0j) - delta_ij sum_k F_(0k|0k)/9.
```

The scalar remainder has `TT(F)=0`. A genuine transverse-traceless graviton
has 44 independent components in this tensor. For example `h_22=1, h_33=-1`
has nonzero TT curvature and satisfies the null vacuum linearized Einstein
equations. It cannot belong to the scalar image.

The device independently evaluates all 3,025 Riemann coordinates for the scalar
profile, the conformal metric, and this spin-two control. It checks the exact
curvature identity above and all 121 Einstein components. With `p dot v=1`,
the scalar profile has `G_ab=9 p_a p_b`, which is nonzero, whereas the spin-two
control has `G_ab=0`. Integer multiplication by nine avoids a floating-point
transverse-trace projection.

**Conclusion:** within the frozen direct-spinor, fixed-weight, specified-target
class, a parent satisfying the stated h/psi operator equation cannot surject
onto the 44 null-momentum transverse-traceless graviton polarizations. This is
an obstruction to a physically faithful section in that class. Solving the
eight remaining scalar combinations cannot restore its missing spin-two image.

The receipt is `results/ph_null_remainder_v1/report.json`. It binds both preceding
certificates, the inventory, exact replay, and three rejected metadata controls.

The next useful direction is to change an assumption that enters this proof,
not to expand the eight scalar combinations in pursuit of a spin-two section.
In particular, adding target fermions can change the weight bounds; changing
the parent or its constraints requires a separately specified source category.
Direct splitting of the superfield remains a different research question.

Nothing here proves global polynomial vanishing, division by p-squared within the
operator complex, completeness for other parent representations, or irreducibility
of the scalar superfield. Additional target fermions can also invalidate the
specific gravitino weight bounds. Those are distinct questions.
