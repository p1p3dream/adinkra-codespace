# A finite bound for the higher supersymmetry lift

September 12, 2026. This proves existence and a complete grading bound for
a curved homotopy lift on the fixed finite physical T-resolution. It
does not export its higher coefficient matrices, prove an off-shell
formulation, or address every conceivable parent construction.

## 1. Precisely which object is bounded

Let F be the direct sum of the three explicit finite T-free resolutions
of M=M_G+M_F+M_W, with differential d lowering homological degree by one.
Their lengths are 7,9,9. The module M is the already constructed on-shell
physical section module, carrying the established polynomial supercharges
Q_alpha and strict physical closure

```
{Q_alpha,Q_beta}=2 B_alpha,beta(p) I.
```

Here B is the pinned linear-in-momentum supersymmetry bilinear, not the
quadratic mass-shell polynomial q. The distinction matters below.

Give momentum engineering weight two. After regrading the sectors, the
free generator weights in homological degree i are

```
c_G+2i=4+2i, c_F+2i=5+2i, c_W+2i=6+2i.
```

These weights are compatible with the explicit parameter supercharges:
G to F and F to W have constant coefficients, while F to G and W to F
have linear momentum coefficients. Each supercharge has weight one.
The differential d has weight zero.

Introduce 32 central commuting variables xi_alpha and

```
w(xi,p)=sum_alpha,beta xi_alpha xi_beta B_alpha,beta(p).
```

We seek operators A_r(xi), polynomial of xi-degree r, with homological
shift r-1, engineering weight r, and physical parity r modulo two, such that

```
mathcal D=d+A_1+A_2+A_3+A_4,
mathcal D^2=w(xi,p) I.
```

A_1 induces the known Q(xi) on M. Total parity on F is physical parity
plus homological parity, so d and every A_r are odd. Products and
commutators use this convention. An ordinary odd chain map Q_i is
represented in A_1 by (-1)^i Q_i, making d A_1+A_1 d=0.

The construction class is all T-linear polynomial maps with these fixed
gradings on this fixed resolution. It includes every momentum term the
grading permits. It does not include changes of target, auxiliary
extensions, different resolutions with additional shifts, or arbitrary
violations of the stated engineering grading.

## 2. Existence of the recursive polynomial lifts

Let End_T(F) carry the differential [d,-] in the stated total-parity
convention. For a fixed physical parity, multiplying a map on source
degree i by (-1)^(physical parity times i) identifies this with the usual
Hom-complex sign convention. Its homology in positive homological shift
l is therefore Ext_T^(-l)(M,M), which is zero. In shift zero, its homology
is End_T(M). The use of the ordinary Hom complex to compute derived Hom
for a bounded projective resolution is justified by
[Stacks, Lemma 15.75.2](https://stacks.math.columbia.edu/tag/0A66).

The existing maps on the minimum generators lift to A_1 on the resolution
by projectivity and exactness, keeping the prescribed degree-zero component.
This is the projective comparison construction; see also
[Stacks, section 13.19](https://stacks.math.columbia.edu/tag/0643).
All equations are homogeneous, so the lift can be chosen in the stated
engineering degree. There is no need to divide by momentum.

For n>=2, suppose lower orders have been constructed. Let

```
R_n = sum_(a+b=n, a,b>=1) A_a A_b - delta_(n,2) w I.
```

The next equation is [d,A_n]=-R_n. The identity
[mathcal D,mathcal D^2-w I]=0, with w central, implies [d,R_n]=0 once
all lower-order equations hold. For n=2 the shift-zero class of R_2
vanishes because the physical Q(xi) squares to w on M. For n>=3 its
homological shift n-2 is positive, so the preceding negative-Ext vanishing
applies. Hence every recursion has a polynomial solution.

The fixed-weight spaces are finite-dimensional. Taking homogeneous
components preserves these solutions; taking Spin(11)-equivariant
components also does, since the characteristic-zero representation
category is semisimple. Thus Lorentz covariance can be retained. This
is an existence proof, not a claim that the coefficient systems have
already been solved and replayed.

## 3. The grading forces a finite stopping point

For a component of A_r from sector s in degree i to sector t in degree
i+r-1, a coefficient with momentum degree m must satisfy

```
2m = 2-r+c_s-c_t.
```

Since c_s-c_t is at most two, there are no such polynomial coefficients
for r>=5. The complete allowed blocks are:

| Order | Sector blocks | Momentum degree |
| --- | --- | --- |
| A_1 | G to F; F to W | 0 |
| A_1 | F to G; W to F | 1 |
| A_2 | G to G; F to F; W to W | 0 |
| A_2 | W to G | 1 |
| A_3 | F to G; W to F | 0 |
| A_4 | W to G | 0 |

Source and target homological degrees must also exist. This leaves
36,32,14,5 sector/stage block positions, respectively. These are **87
matrix-block positions**, not 87 scalar coefficients or 87 irreducible
Lorentz channels. The rows of the device inventory retain both endpoints.

The recursive existence argument still applies at r=5 and r=6. Since
the space in which a homogeneous A_5 or A_6 could lie is zero, their
obstructions must themselves vanish after A_1 through A_4 are solved.
This is an acyclicity argument, not an extrapolation from several zero
searches.

For practical verification, a residual of order n has shift n-2 and
momentum degree determined by

```
2m = 4-n+c_s-c_t.
```

Residuals of orders five and six can have nonzero coefficient spaces and
should be checked in an exported numerical certificate. At n>=7 even
the residual coefficient space is zero by grading. Thus checking the
chain-map equation and the complete coefficients of mathcal D squared
through xi-degree six suffices. No higher-order search is needed in this
construction class.

## 4. What can be skipped, and what cannot

This finite construction uses the T-resolutions directly. Building the
infinite R-free fermion and Weyl resolutions is not a prerequisite for
lifting physical supersymmetry up to homotopy on F. Their q-nullhomotopies
remain useful for other purposes, but need not block this route.

Conversely, the theorem does not supply strict anticommuting supercharges
on the free parameters at each homological level. The higher A_r terms
are essential permitted corrections. Nor does it change H_0(F)=M into
an off-shell module: M is still annihilated by q. A curved homotopy lift
of an on-shell representation is not an off-shell auxiliary completion.

The remaining computational deliverable is concrete:

1. Construct all homogeneous Lorentz-equivariant A_1 chain-map blocks,
   preserving the recorded parameter-level maps.
2. Solve the finite constant/linear systems for A_2, then A_3, then A_4.
3. Export their actual coefficients or exact operator factors.
4. Verify all polynomial residuals through xi-degree six.

The recursive systems are linear in the new A_r once lower orders are
fixed. Nonlinear lower-order products are known right-hand sides, not
new simultaneous unknowns. Lorentz reduction should precede any dense
solve; the raw coefficient count is not an implementation prescription.

## 5. Device inventory and scope

`physical_susy_arity_bound.cu` reads the sealed `PHYSREG1` data and checks
1440 operation/residual sector-stage possibilities. It verifies the
allowed block list independently of the degree formula and obtains

```
operation block counts: 36,32,14,5,0,0,0,0,
residual block counts: 33,44,33,28,12,4,0,0.
```

The first residual count is for the chain-map equation at order one.
Thirteen forbidden higher-order slots appear under a deliberately wrong
grading shift, providing a boundary control. The device also records
dense coefficient counts before Lorentz reduction, explicitly labeled as
such; these are not counts of independent physical parameters.

All numerical degree, multiplicity and count arithmetic is GPU-resident.
The `SUSYART1` payload contains its full inventory, not just totals. The
runner binds the incoming 68-suite index and full sanitizer/replay receipts.
The all-order bound and existence statements rely on the proof above,
not on treating 1440 numerical rows as a universal theorem by themselves.

No A_1 blocks above the already recorded parameter level, and no A_2,
A_3 or A_4 coefficient arrays, are exported by this inventory certificate.
It establishes a finite, precisely scoped next calculation, not completed
off-shell irreducibility.
