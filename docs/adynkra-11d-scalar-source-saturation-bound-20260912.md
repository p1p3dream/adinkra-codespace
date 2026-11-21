# A finite saturation bound for the constrained scalar source

Refinement: `adynkra-11d-quadric-saturation-refinement-20260912.md` improves
the conservative bounds below to 152 for the source and 652 for the gauge
image, using ten charts and 9,920 gauge generators. The original proofs
and bounds below remain valid.

September 12, 2026. Characteristic zero throughout.

## Result and boundary

Let `R=k[p_0,...,p_10]/(s)`, where `s=-p_0^2+sum_(i>0) p_i^2`, and let
`m=(p_0,...,p_10)`. In the polynomial scalar superfield module U, let J act
through the radical supersymmetry generators, and put `C=Ann_U(J^15)`.
Then, with the cyclic regular-module identification described below,

```
J^2 subset C,
m^166 C subset J^2,
C = (J^2 :_U m^166).
```

The exponent 166 is explicit and conservative. This is a saturation bound
for this particular on-shell source. It is NOT a Castelnuovo-Mumford
regularity computation, a bound on all parent constructions, a gauge
resolution, or an off-shell irreducibility theorem.

The argument is an algebraic proof supported by a finite GPU certificate.
The device does not enumerate the full rank-2^32 scalar module.

## 1. Polynomial source convention

Write `N=slash(p)` and `D_i=Q(N e_i)`, for i=1,...,32. Modulo s, these
radical operators have no theta-multiplication term:

```
D_i = sum_a N_ai partial_theta_a.
```

This uses the pinned dual-spinor convention and the radical identity for
the translation bilinear. Their anticommutators vanish. Let A be the
supersymmetry Clifford algebra over R and identify `A -> U` by acting on
the top theta monomial. The PBW-to-theta change of basis is triangular
with diagonal entries +/-1, so both directions are polynomial over R.

The even operators D_i D_j commute with A. Consequently the sum of their
images on U identifies exactly with the ideal J^2 in the regular module.
This statement is not an identification of all U with the constrained C.

## 2. A contraction on a null chart

Choose a constant null vector n and set `ell=p dot n`. On the open set
where ell is invertible, define

```
M = slash(n)/(2 ell),
P = NM,
C_i = sum_a M_ia theta_a.
```

Here C_i denotes a creation operator, not the source module C. Clifford
relations give

```
N^2=M^2=0,  NM+MN=I,
NMN=N,  MNM=M,  P^2=P,  tr(P)=16.
```

Thus the radical directions form a locally split rank-sixteen summand.
Set

```
H = sum_i C_i D_i,
K = sum_i D_i C_i = 16-H.
```

H counts theta degree in that summand, with spectrum 0,...,16. Local
freeness suffices; no choice of a global radical basis is required.
The fifteen-fold derivative constraint says exactly that H-degree is
at most fourteen. This theta grading is complementary to radical ideal
degree under the top-monomial identification.

The projected anticommutator `{D_i,C_j}=(MN)_ji` gives

```
K^2-K = sum_(i,j) D_i D_j C_j C_i,
S_2 = sum_(i<j) D_i D_j C_j C_i = (16-H)(15-H)/2.
```

For clarity, the first identity uses
`sum_(i,j) D_i (MN)_ij C_j = sum_i D_i C_i`, which follows from NMN=N.
Hence it also holds in the redundant 32-generator notation, not only
in an independently chosen sixteen-generator basis.

## 3. Polynomial inverse on the constrained degrees

There is a degree-fourteen polynomial f with

```
f(t) = [2/16!] sum_(k=0)^14 (-1)^(14-k) binomial(16,k)
                       product_(0<=j<=14, j!=k) (t-j),
f(k) = 1/binomial(16-k,2),  k=0,...,14.
```

The second equality follows directly by evaluating the Lagrange factors.
Therefore every u in C localized at ell obeys the explicit formula

```
u = sum_(i<j) D_i D_j [C_j C_i f(H) u].
```

Each C_i has denominator ell and H has denominator ell. The expression
in brackets has denominator at most ell^16: two creation operators plus
at most fourteen powers of H. Constants such as 2 and 16! are units in k.
Multiplying by ell^16 therefore gives a polynomial radical-pair image.
Since U is free over the domain R, equality after localization implies

```
ell^16 C subset J^2
```

inside U, without an unspecified further localization factor.

## 4. Eleven charts give a global finite exponent

Use the eleven constant null vectors

```
e_0+e_1, e_0-e_1, e_0+e_i (i=2,...,10).
```

Their linear forms are

```
ell_0=-p_0+p_1, ell_1=-p_0-p_1,
ell_i=-p_0+p_i (i=2,...,10).
```

They generate m, as the explicit inverse shows:

```
2p_0=-ell_0-ell_1,
2p_1= ell_0-ell_1,
2p_i=2ell_i-ell_0-ell_1.
```

Every degree-166 monomial in eleven generators has some exponent at
least sixteen, since `11*15=165`. Thus

```
m^166 subset (ell_0^16,...,ell_10^16),
m^166 C subset J^2.
```

To justify the reverse saturation containment, first note that J^2 is
annihilated by J^15 on every nonzero null chart: there are only sixteen
independent radical directions. The same polynomial identity holds over
R by torsion-freeness, so J^2 is contained in C globally.

If `m^166 u subset J^2`, applying any fifteen-fold radical operator gives
`m^166 D_I u=0`. U is torsion-free and m contains nonzero elements, hence
`D_I u=0`. This proves `u in C` and the stated equality.

In particular, C/J^2 is supported at the origin and is annihilated by a
known ideal power, rather than merely by an unspecified power.

## 5. Consequence for a future explicit gauge presentation

Suppose `F_C:C -> R^5115` is the chosen extended scalar curvature map,
and put `G_0=J^2 intersect ker(F_C)`. The same argument gives

```
ker(F_C) = (G_0 :_U m^166).
```

Indeed saturation first places u in C, then torsion-freeness of the
curvature target forces F_C(u)=0. The other inclusion follows from the
source bound. This is useful only after G_0 has a genuine presentation.
It does not supply missing generators of G_0 by renaming that kernel.

## 6. Exact GPU support and arithmetic bounds

Source: `cuda/scalar_source_saturation_homotopy.cu`.
Receipt directory: `results/scalar_source_saturation_homotopy_v1`.

The device checks:

- the factorized interpolation numerator at all seventeen integer degrees;
- all 65,536 radical exterior masks and all 120 unordered pairs per mask,
  using explicit fermionic creation and annihilation signs;
- the complete retraction identity on degrees 0 through 14 and zero action
  on degrees 15 and 16;
- every coefficient of the eleven-dimensional Clifford relations;
- every coefficient of the null-chart anticommutators, the eleven constant
  slash squares, trace identities, and the explicit chart inverse.

Negative controls reverse the creation order, change the interpolation
normalization, and corrupt the chart linear form. Observed nonzero counts
are respectively 65,519, 65,519, and 352.

The interpolation denominator is `16!/2=10,461,394,944,000`. For evaluations
at t=0,...,16, each product of fourteen distinct nonzero differences has
absolute value at most 16!/2. The sum of binomial weights is below 2^16.
Thus the sum of absolute term bounds is below `2^16*(16!/2)<2^63`.
On degrees 0 through 14 only the matching Lagrange term is nonzero and
multiplication by binomial(16-t,2) gives exactly the denominator. At the
last two degrees the exterior coefficient is zero. No overflowing
intermediate is hidden by a final cancellation.

The queue passed full memcheck and full custom-kernel racecheck, followed
by identical ordinary replays. CPU work is input/output, orchestration,
and provenance hashing; all coefficient and exterior arithmetic is CUDA.
The denominator-count and pigeonhole arguments above are proofs, not
GPU rank extrapolations.
