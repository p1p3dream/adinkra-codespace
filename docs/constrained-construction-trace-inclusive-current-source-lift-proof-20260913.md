# A trace-inclusive metric lift into the current two-constraint scalar source

September 13, 2026. Positive source/gauge compatibility result.

## Explicit lift

Let Omega be the bound primitive Lorentz scalar at theta16 and
Omega_(2j)=L^j/j! the paired scalar at theta degree2j. Let s=p² in the
historical normalized Cartan convention. Define

```
P = (-527104 s² Omega24 + 1412864 s³ Omega28
     -40483840 s⁴ Omega32)/819,
V_plus  = Omega + P,
V_minus = Omega - P.
```

The theta20 correction is zero. No935 or other source channel is used.
Every term has theta degree minus twice momentum degree16. In particular,
V_plus/minus(p=0)=Omega without an inverse momentum or singular rescaling.

Using the existing graviton lifts U_plus/minus, define for an unrestricted
symmetric metric tensor h

`J_sigma(h)=U_sigma(h-tr(h)G^-1/11)+(21/11)tr(h)V_sigma`.

The new results are the polynomial identities

`M_sigma J_sigma(h)=0`, `N J_sigma(h)=0`,
`F120 J_sigma(p tensor xi+xi tensor p)=0`.

Thus the complete trace-inclusive metric map now lands in the CURRENT
constrained source C_sigma and retains the OLD rank120 metric Ward identity.
This does not assert that every supergravity field or gauge parameter has
been constructed, or that the new row-generated Weyl observation has this
same gauge kernel.

## 1. Field/Omega versus operator/Omega is joined explicitly

The scalar field polynomial Omega and the D-operator Omega(D) were not
identified by their labels. The new producer applies the actual field-to-D
symbol map to every one of its807980 source coordinates: reverse the32
spinor indices and multiply the selected metric signs. The result equals
the original scalar exactly, with no rescaling.

An independent explicit index/permutation computation agrees with the bit
formula. Degree16 contributes reversal sign(-1)^120=+1. Therefore its field
Clifford image is the already bound raw operator256A. Inherited complete
receipts give zero on every odd-q row/column and extreme block

`A_extreme=[[0,3960],[3960,0]]`.

No full PBW matrix was regenerated.

## 2. Exact scalar-profile equations

At unit nonnull momentum, Omega_(2j) has eigenvalue

`B_j(q)=[t^j](1+t)^(8-q)(1-t)^(8+q)`.

The new gate independently checks these values by combinatorial sums and
paired Clifford occupation DP on all65536 states, for j=8,10,12,14,16:
327680 exact comparisons. This also rechecks the value of the pre-existing
traceless-graviton correction at charge6.

For the plus branch the three equations on the correction C_plus(q) are

`C_plus(8)=-1013760`,
`C_plus(3)=0`,
`C_plus(6)=-2252800/13`.

The minus correction has all signs reversed. At q=-8,-3,-6 the same values
hold because the selected paired scalar degrees are even.

With columns j=12,14,16, the coefficient matrix is

```
1820  120   1
  50  -10  -1
 364   64   1
```

Its exact determinant55440 is nonzero. Device Cramer determinants, common
content normalization and full substituted equations give precisely the
coefficients displayed above, with denominator819. Ten wrong-sign controls
fail as required. No modular-rank extrapolation is used.

## 3. Membership in C_sigma

At the reference momentum, M_sigma is supported only on the extreme
q=+/-8 two-dimensional block. Its relevant factor is A+sigma3960.
There, V_sigma is256A+C_sigma(8)I. Both complete2x2 products vanish exactly:

`(A+sigma3960 I)(256A-sigma1013760 I)=0`.

The old N constraint is supported only on the two672 modules at q=+/-3.
The primitive scalar is zero there and C_sigma(3)=0. Hence N V_sigma=0
on its entire support, not merely on one highest state.

The previously certified U_sigma already belongs to both constraint
kernels for every traceless h. Linearity therefore gives both source
constraints on J_sigma(h).

## 4. The complete metric gauge identity, not a trace-only shortcut

Use the genuine Spin(10)-scalar

`S10=2z²-(4/5)sum_i v_i v_-i`,

not the mixed raw T10. For xi=e, delta h=2e tensor e has trace2 and
traceless part(5/11)S10. The old trace-gauge certificate states

`F120[(5/11)iota(S10)+(42/11)Omega]=0`.

However the current U_sigma(S10) has the additional correction
sigma R, with R(6)=18923520/13. The new trace lift must cancel that too.
The remaining scalar gauge residual is

`F120[5 sigma R+42 C_sigma]/11`.

The chosen correction obeys

`5 sigma(18923520/13)+42 C_sigma(6)=0`.

This is the checked third equation. Imposing C_sigma(6)=0 instead would
have been incorrect for the current traceless lift.

For xi transverse to e, the metric variation has trace zero and its
traceless tensor has T(e,e)=0. The current U_sigma has no correction on
these mixed10 directions, so the old exact F120 mixed-vector gauge
identity applies unchanged. The scalar and mixed10 span all11 parameter
directions at the reference point.

## 5. Global extension and scope

All source maps and operators used here are Lorentz-equivariant and
polynomial, with the same combined grading. Scaling transports the full
unit-ray identities to nonzero rescalings; complex Lorentz covariance
covers the nonnull locus. Every coefficient is polynomial in momentum,
so its vanishing on that dense locus extends the identities to the null
cone and origin. This proves polynomial composition identities only.
It does not prove exactness of a gauge complex on singular fibers.

The four-profile class is explicit, not the full class of homogeneous
scalar-input corrections: theta24 also permits an STF(p^4)/935 channel.
A positive solution within the smaller span needs no exclusion of that
additional possibility. No auxiliary-channel expansion was performed.

The evaluated pointwise rank120 image still has its recorded physical-null obstruction.
This new source lift does not alter its null image or turn it into the
physical supergravity representation. It also does not prove all-Q gauge
invisibility under the newer E_W observation, which can see other generic
multiplicity types. That question needs its own row/source composition.

## Receipt

`results/constrained_construction_trace_lift_v1/sealed_report.json`

SHA256:
`b580eebfe3a406cfe52abf0c385fe5aedde44eaabbc4db4708a7a3b134e85fd6`.

Normal, memcheck, synccheck and replay pass with identical JSON and binary
payloads. All29 source/input/artifact bindings were verified after retrieval.
All scientific arithmetic ran on the GPU. Host work was compilation,
orchestration, hashing and file IO. No commit or deployment was made.
