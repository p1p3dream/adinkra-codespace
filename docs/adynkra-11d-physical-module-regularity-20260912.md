# Finite regularity and higher-resolution bounds for the physical module

September 12, 2026. Characteristic zero, with the same fixed on-shell
physical module as the polynomial-generation theorem. This result gives
complete degree and length bounds, not explicit higher differential matrices
and not an off-shell auxiliary completion.

## 1. Statement and rings

Put T=k[p_0,...,p_10], q=p^2, R=T/(q), and Q=Proj(R), the smooth
nine-dimensional quadric. Let M_G, M_F, M_W be the three sectors of
M=im F_C=Pbar from `adynkra-11d-physical-polynomial-generation-20260912.md`.
All gradings here are polynomial momentum degrees, not theta levels.

Each sector has a minimal linear T-free resolution. Its invariants are:

| Sector | Minimum generator degree | Depth | Regularity over T | Projective dimension over T |
| --- | ---: | ---: | ---: | ---: |
| G | 2 | 4 | 2 | 7 |
| F | 3 | 2 | 3 | 9 |
| W | 4 | 2 | 4 | 9 |

Writing F_i=T(-d_min-i)^(beta_i), the complete Betti sequences are:

```
G: 330, 627, 517, 341, 166, 55, 11, 1
F: 1408, 5248, 10560, 14784, 14784, 10560, 5280, 1760, 352, 32
W: 1144, 5434, 13068, 20328, 21780, 16335, 8470, 2904, 594, 55
```

These are T-Betti numbers. Over the mass-shell ring R, the minimal free
resolution is instead infinite, linear, and eventually two-periodic:

```
beta_R,i = sum_{j>=0} beta_T,i-2j.
```

The eventual ranks in either parity are respectively 1024, 32384, 45056.
They are ranks of free resolution terms, not physical polarizations.

## 2. Complete cohomology, with a finite wall argument

Retain the actual homogeneous bundles E_G,E_F,E_W and their parabolic
conventions from the polynomial-generation proof. Their section weights are

```
lambda_G(d)=(d-1,1,1,1,0),
lambda_F(d)=(d-3/2,3/2,1/2,1/2,1/2),
lambda_W(d)=(d-2,2,0,0,0).
```

Use the Borel-Weil-Bott theorem for these bundles: a singular shifted
weight has no cohomology; otherwise the Weyl element making it dominant
determines the unique cohomological degree and resulting representation.
The full-flag statement and singular vanishing are in Kumar,
[section 7, Theorem 8 and Exercise 13](https://kumar.math.unc.edu/notes/kumar_notes_03.pdf).
To pass to Q, use the projection from the full flag variety. The last four
weight coordinates are Levi dominant, so relative Borel-Weil has only
degree-zero direct image, the required homogeneous bundle. Leray gives
the same cohomology. The dual/parabolic convention is the one already
fixed by the actual physical fibres; B_5 representations are self-dual.

For B_5, twice rho is (9,7,5,3,1). Thus the doubled shifted weights are

```
G: (2d+7, 9,7,5,1),
F: (2d+6,10,6,4,2),
W: (2d+5,11,5,3,1).
```

The positive roots are e_i and e_i plus or minus e_j, i<j. A weight is
singular exactly when a coordinate is zero or two absolute coordinates
coincide. For a regular weight x its cohomology degree is

```
#{i:x_i<0} + #{i<j:x_i-x_j<0} + #{i<j:x_i+x_j<0}.
```

Only the first coordinate varies with d. The other four are positive,
strictly decreasing constants. Consequently the only walls are x_1=0
and x_1=plus or minus one of those four constants. This is an exhaustive
finite list for every integer d, not an extrapolation of sampled grades.
Sorting absolute values and subtracting twice rho yields:

* H^0(E_s(d)) is the established section representation for d>=d_min.
* H^9(E_s(d)) is nonzero exactly for d<=-9, in every sector.
* The only intermediate groups are those in the following table.

| Sector | Twist d | Cohomology degree | Spin(11) representation |
| --- | ---: | ---: | --- |
| G | -2 | 3 | trivial, dimension 1 |
| G | -5 | 6 | trivial, dimension 1 |
| F | 1 | 1 | spinor, dimension 32 |
| F | -7 | 8 | spinor, dimension 32 |
| W | 1 | 1 | vector, dimension 11 |
| W | 2 | 1 | adjoint, dimension 55 |
| W | -6 | 8 | vector, dimension 11 |
| W | -7 | 8 | adjoint, dimension 55 |

All unlisted groups vanish. For example G at d=-2 has shifted weight
(3,9,7,5,1), which sorts to twice rho through three inversions. At d=-5
the first coordinate is -3, giving six negative positive-root pairings.
The extreme positive and negative chambers remain unchanged forever.
As a sign check, K_Q=O_Q(-9) and E_s^*=E_s(2b_s), with 2b_s=2,3,4;
Serre duality pairs precisely the displayed intermediate groups.

## 3. From cohomology to a finite free-resolution bound

The earlier theorem identifies M_s with its complete graded section module.
The Cech complex of the standard projective cover therefore gives

```
H^0_m(M_s)=H^1_m(M_s)=0,
H^i_m(M_s)_d = H^(i-1)(Q,E_s(d)), i>=2.
```

Indeed, the first two local cohomology groups are the kernel and cokernel
of the map from M_s to its complete section module, hence vanish. The
remaining equalities follow by deleting the degree-zero term of that
same Cech complex. Using T or R makes no difference to this complex.

The first nonzero local cohomology degrees are 4,2,2, giving the stated
depths. Regularity is max(d+i) over nonzero H^i_m(M)_d; equivalently it
is the maximum shift minus homological degree in a minimal polynomial
free resolution. See Eisenbud, Huneke and Ulrich,
[section 2 conventions](https://arxiv.org/pdf/math/0405373).
For G the intermediate contributions are -2+4=-5+7=2. For F the largest
is 1+2=3; for W it is 2+2=4. Top local cohomology contributes -9+10=1
in each case. This proves regularity 2,3,4 exactly.

T is regular of dimension eleven. Hilbert syzygy gives finite projective
dimension, and the
[Auslander-Buchsbaum formula](https://stacks.math.columbia.edu/tag/090V)
then gives projective dimensions 7,9,9. Minimality forces each successive
free shift to increase by at least one. Since M_s is generated in the
single degree d_min and its regularity equals d_min, every shift in
homological degree i is exactly d_min+i. Thus the entire T-resolution
is linear, not just its already constructed first relation map.

## 4. Exact Betti numbers and why finitely many coefficients suffice

Let H_s(t)=sum_d dim H^0(Q,E_s(d)) t^d. A finite T-free resolution gives

```
(1-t)^11 H_s(t) = sum_i (-1)^i beta_T,i t^(d_min+i).
```

The dimensions on the left are fixed by the established section weights
and the Weyl dimension formula. The device evaluates these in exact integer
arithmetic, cancelling denominators before multiplication. The coefficient
of t^d is the eleventh finite difference of the section dimensions.

There are only nine positive roots involving the varying first weight
coordinate. The Weyl dimension is therefore a polynomial in d of degree
nine for all d>=d_min. For d>=d_min+11 every term in the finite difference
lies in this polynomial range, so that coefficient vanishes identically.
Checking the initial coefficients through that bound is sufficient even
without the independent projective-dimension bound. The device checks
through d=32 and obtains the Betti sequences above, with zero coefficients
outside the predicted support. No uncomputed-degree conjecture is used.

Additional checks are nonnegative Betti numbers, nonzero last terms, zero
alternating sums, and recovery of the generic R-ranks (84,128,44). For
the last check, H_R(t)=(1+t)/(1-t)^10, so rank_R(M_s)=-n_s'(1)/2 where
n_s(t)=(1-t)^11 H_s(t). The first Betti numbers independently agree with
the complete Cartan gauge presentation: 627,5248,5434.

## 5. What happens over the mass-shell ring

Multiplication by q annihilates M_s. Apply the Eisenbud-Shamash construction
to its finite T-free resolution. For a quadratic hypersurface and a module
with a linear T-resolution, the resulting R-resolution is minimal and
linear; see Eisenbud and Schreyer,
[Proposition 5.3 and its proof](https://epiga.episciences.org/15355/pdf).
Its underlying free terms are

```
G_i = direct_sum_{j>=0} (F_(i-2j) tensor_T R)(-2j).
```

All these summands have shift d_min+i, yielding the claimed Betti formula.
The higher homotopy of order j maps F_a into F_(a+2j-1) with internal
degree 2j. Their linear shifts force every nonzero matrix entry to have
degree one. In particular all differentials vanish modulo m, establishing
minimality. There is no hidden cancellation of the displayed free terms.

The finite T-length also bounds the homotopy orders: 2j-1<=pd_T, hence
j<=4 for G and j<=5 for F,W. After finitely many initial terms, shifting
the divided-power index gives the same two alternating differentials,
with grading shifted by two. The eventual free ranks are the even and
odd sums of the T-Betti numbers, equal because their alternating sum is
zero. This proves a finite seed plus a periodic tail, not a finite
R-free resolution. It does not claim those differential matrices or
higher homotopies have already been exported.

## 6. Certificate and remaining work

`cuda/physical_module_regularity.cu` checks 159 shifted-weight rows,
three minimum-degree singular-wall checks, exact dimensions, local
cohomological invariants, and all Hilbert-numerator coefficients through
degree 32. All mathematical arithmetic executes on the GPU. Host work
is compilation, launch, transfer, serialization, and provenance hashing.
This is a tiny finite calculation, not a GPU-saturation workload.

The runner binds the complete incoming 63-suite index, preceding proofs
and receipts, source dependencies, full memcheck and synccheck runs, and
identical JSON and binary payload replays. The global arguments above,
not sanitizer success or a finite character table alone, establish the
all-degree statements.

Next, construct actual minimal higher relation maps within these bounds,
and their finite homotopies if a full R-resolution is needed. This is a
resolution of the already defined on-shell physical section module.
Using T to resolve a module annihilated by q does not turn it into an
off-shell module. No conclusion about unrestricted parent constructions,
the original scalar-source free gauge kernel, or off-shell irreducibility
is asserted here.
