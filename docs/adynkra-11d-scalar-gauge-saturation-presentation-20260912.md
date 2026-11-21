# Explicit gauge images and a finite saturation presentation

Refinement: `adynkra-11d-quadric-saturation-refinement-20260912.md` improves
the conservative bounds below to 152 for the source and 652 for the gauge
image, using ten charts and 9,920 gauge generators. The original proofs
and bounds below remain valid.

September 12, 2026. Algebraic construction over the characteristic-zero
mass-shell ring R used in the scalar-curvature descent proof.

## Result, with the important limitation first

The scalar curvature kernel now has an explicit polynomial submodule H,
given by 10,416 A-module generators, with the proved equality

```
ker F_C = (H :_U m^716).
```

Here A is the rank-2^32 scalar supersymmetry Clifford algebra over R.
The generators are finite factored Clifford/exterior formulas, not
10,416 materialized matrices on that enormous component space.

A finite system of polynomial, supersymmetry-compatible constraints on
gauge parameters realizes the entire kernel exactly, as described in
section 7. This is a constrained-parameter gauge presentation. It is NOT
an unrestricted free-parameter gauge generator list for the saturated
kernel, a minimal presentation, a finite free resolution, an ambient
polynomial scalar curvature matrix, or an off-shell formulation.

In particular, this does not conceal the remaining saturation computation
by calling an unknown kernel a gauge map. H and the exponents are explicit;
free generators of its saturation are still a separate practical task.

## 1. A covariant dual for the seed

Write N=slash(p), choose one of the eleven constant null chart vectors n,
and put `ell=p dot n`, `M=slash(n)/(2ell)`. On the radical E=im N,

```
b_E(r,s)=r^T C M s
```

is symmetric and nondegenerate. Its inverse, interpreted as a tensor with
image in E, is the polynomial matrix

```
T=N C^(-1).
```

Indeed `T C M r=NM r=r` for r in E. Symmetry follows from the charge-gamma
identities. The value of b_E does not depend on the chart vector: for a
second M', `(M-M')s` lies in E, and E is isotropic for C.

For a physical curvature v, take its four-form component G and set
`A_v=i_n G/ell`. For each ordered triple I define

```
H_I(n)=sum_a n^a C Gamma_(aI),
beta_v=(1/ell) sum_I eta_I (A_v)_I H_I(n),
d_n(v)=T beta_v T^T in Lambda^2 E,
eta_I=product_(i in I) eta_ii.
```

The matrix d_n(v) is read as antisymmetric bivector coefficients on
ordered spinor pairs. It is the adjoint of the seed map m using b_E on E
and the physical three-form metric. On physical potentials that metric
is independent of the choice of gauge representative: p-wedge gauge
terms pair to zero against transverse on-shell forms. The displayed
formula also provides a rational ambient extension of d_n, with
at most ell^2 in its denominator.

The normalization for THIS dual is

```
tr_(Lambda^2 E)(d_n m)=tr_P(m d_n)=2688.
```

The device verifies the stronger coefficient statement

```
-sum_I eta_I tr(H_I T H_I T) = 5376 ell^2
```

at every quadratic momentum monomial for each of the eleven constant
null n. Dividing by `2ell^2` gives the normalization. Trace on the ambient
spinor bivectors is legitimate: the operator's image lies in Lambda^2 E,
so the quotient contributes zero trace. Charge matrices cancel inside
the trace, which is how the device evaluates the signed Clifford words.

Do not copy the earlier fixed-coordinate Euclidean normalization 672
into this covariant inverse-metric formula. The intrinsic inverse metric
changes the bivector dual normalization. An initial test doing exactly
that detected a factor-four discrepancy; its diagnostic is retained in
`results/scalar_source_gauge_dual_v1/normalization_diagnostic`. The final
2688 identity is checked coefficient by coefficient, not assumed from
a favourable momentum sample. This changes no earlier fixed-fibre map
or certificate.

## 2. Lift an endomorphism through the active Clifford algebra

Let `B=C N` be the translation form. The complement to E determined by n
is im M. Its inverse metric tensor is

```
Bsharp=M C^(-1),  Bsharp B=MN.
```

Let sigma identify A/J with the Clifford subalgebra on this complement.
It sends the class of Q_i to `Q(MN e_i)`. This is an algebra homomorphism:
the complement maps isomorphically to the nondegenerate quotient, with
the same Clifford form.

For an endomorphism X of the 256-dimensional physical module, its lifted
Clifford expansion is

```
sigma(X) = (1/256) sum_(k=0)^16 [(-1)^(k(k-1)/2)/k!]
  sum_(I,J) Bsharp^(i1,j1)...Bsharp^(ik,jk)
       tr_P(Q_[I] X) Q_[J].
```

Brackets mean normalized antisymmetrization; all indices run through the
redundant 32 spinor coordinates. Q_[I] inside the trace is the physical
curvature action. Q_[J] outside it is multiplication in the source A.
Contraction with Bsharp automatically selects the active complement, so
no additional sixteen-dimensional basis or inverse is required.

This identity follows by choosing an orthogonal active basis. Distinct
Clifford words are trace-orthogonal; a word of length k has square
`(-1)^(k(k-1)/2)` times its metric product. The factor 1/k! removes the
repeated permutations. This reduces exactly to the previously proved
`1/(256*2^k)` formula in the pinned active basis. All expressions are
tensorial, so the redundant-coordinate formula follows.

## 3. An explicit chart section into J^2

Let `q_2:Lambda^2 E -> J^2` send `r wedge s` to Q(r)Q(s). Define

```
L_n(v) = 1/(2688*256) sum_(k=0)^16 [(-1)^(k(k-1)/2)/k!]
  sum_(I,J) Bsharp^(i1,j1)...Bsharp^(ik,jk)
       Q_[J] q_2(d_n(Q_[I] v)).
```

This is the lifted form of the layer section. To verify it, write
`d_n(v)=sum_t lambda_t(v) t`. The Clifford expansion reconstructs the
rank-one endomorphism `v lambda_t`. Applying the comparison gives

```
F_C L_n(v) = [sum_t lambda_t(m(t))/2688] v = v.
```

Every d_n output lies in Lambda^2 E. Its formula has two explicit N
factors. Each Bsharp has one ell denominator, and d_n has at most two.
Therefore

```
ell^18 L_n(P) subset J^2
```

with an explicitly polynomial numerator, not merely a fibrewise lift.
The same finite numerator formula is defined on ambient curvature input;
its right-inverse identity is asserted only on P.

L_n is linear for the ACTIVE complement subalgebra sigma(A/J), not for
all A. Radical multiplication need not annihilate its values. This does
not contradict the proved impossibility of a fully supersymmetry-linear
section into the scalar source.

## 4. Small polynomial gauge-generator family

For each chart n and each ordered pair i<j put

```
e_ij=D_i D_j,
m_ij=(N e_i)^T C Gamma_4 (N e_j),
g_(n,ij)=ell^18 e_ij - ell^18 L_n(m_ij).
```

Both terms are in polynomial J^2 and their scalar curvatures agree.
Thus every g_(n,ij) is in the actual gauge kernel. Also every radical
triple `D_i D_j D_k` is in that kernel, because the comparison kills J^3.

Let H_n be their left A-span for one chart, and H the sum over all charts.
There are 496 pair generators per chart and 4960 common triple generators:

```
11*496+4960=10416 generators for H over A.
```

The A-span is essential. The individual chart section is not A-linear,
but F_C is, so every A-multiple of these kernel elements is still gauge.
No new common-parent enumeration is involved.

## 5. Clear the remaining active-lift denominators

For any ordered PBW word a of length at most 32,

```
ell^32 [a-sigma(a mod J)] in J.
```

Proof: each generator changes by
`Q(e_i)-Q(MN e_i)=Q(NM e_i)`. It is a polynomial radical generator divided
by ell. Expand the difference of the products, or use a telescoping sum.
Every term contains at least one radical factor and has denominator at
most ell^32. R-linearity extends the assertion to all a in A.

The section L_n is sigma(A/J)-linear. Write
`Lnum_ij=ell^18 L_n(m_ij)`, which is polynomial in J^2. Then

```
ell^32 {ell^18 a e_ij - ell^18 L_n(Q(a)m_ij)}
 = ell^32 a g_(n,ij)
   + ell^32 [a-sigma(a mod J)] Lnum_ij
```

lies in H_n, since the last term is in J^3. This establishes membership
in the POLYNOMIAL triple ideal, not just in its localization.

For any v in `G_0=J^2 intersect ker F_C`, choose a polynomial expression
`v=sum a_ij e_ij`. The L_n terms sum to zero. Consequently

```
ell^50 G_0 subset H_n.
```

## 6. Global bound for the entire scalar gauge kernel

Let G=ker F_C. The source homotopy already proves
`ell^16 C subset J^2` on each chart. Hence

```
ell^16 G subset G_0,
ell^66 G subset H_n subset H.
```

The eleven ell forms generate m. Every degree-716 monomial in them has
one exponent at least 66, because `11*65=715`. Thus

```
m^716 G subset H.
```

Conversely G is saturated inside U: if a nonzero scalar multiple of u
lies in G, the polynomial fifteen-fold constraints first put u in C;
torsion-freeness of the curvature target then gives F_C(u)=0. Since
H is contained in G, this proves the claimed equality

```
G=(H :_U m^716).
```

This is a certified finite saturation exponent for a specified gauge
image. It is not a numerical claim about eventual zero kernels or a
universal regularity theorem.

## 7. Complete constrained gauge parameters, without a circular F equation

There is an explicit exact presentation if constrained gauge parameters
are allowed. For chart n let

```
B_n=A tensor [Lambda^2(k^32) direct_sum Lambda^3(k^32)],
K_n:B_n -> U
```

be the A-linear map taking pair basis vectors to g_(n,ij) and triple
basis vectors to D_i D_j D_k. Define the gauge-parameter module by the
finite polynomial equations

```
V_g = {(u,z_0,...,z_10) in U direct_sum sum_n B_n :
             ell_n^66 u=K_n z_n for every n}.
```

All equations are A-linear, since ell is central and K_n is A-linear.
The map

```
K_src: V_g -> C,  (u,z_0,...,z_10) |-> u
```

is consequently supersymmetry-compatible. Its image is exactly G:

- Each displayed equality forces u into G by saturation.
- For every u in G, the proved chart membership provides all eleven z_n.

Therefore `F_C K_src=0` and `im K_src=ker F_C` in this explicitly declared
constrained-parameter category. The equations defining V_g use the known
polynomial K_n, not the unknown saturated map F_C as a black-box condition.

This is not a claim that K_src has an unrestricted free domain. The
practical unsaturated gauge-generator problem has been replaced by an
explicit, finite constrained presentation, not silently solved by it.
A small conventional free gauge complex would require further work;
over the singular hypersurface ring a finite free resolution must not
be assumed to exist.

## GPU evidence and scope

`scalar_source_gauge_dual_v1` checks all 726 quadratic trace coefficients,
charge/inverse-metric symmetry, and a wrong-normalization control. It
passes full memcheck, full custom-kernel racecheck, and exact replay.
The source-saturation suite supplies the exterior homotopy identities.
The earlier physical Clifford proof supplies the trace expansion argument.

The finite gauge formulas and denominator counts are the algebraic proof
above. No claim is made that the enormous gauge matrices, their saturated
free generators, or a full resolution were expanded and GPU-reduced.
