# An explicit ambient theta-29 scalar curvature block

September 12, 2026.

## Result

The constrained scalar comparison's theta-29 fermionic curvature component
has a polynomial extension to the entire ambient theta-29 component space.
In complementary spinor-three coordinates its explicit formula is

```
F_3 = (1/70) Pi_2(slash(p) Y) + 5 i_p Pi_3(Z).
```

It is linear in momentum. There are no chart denominators. Its restriction
to the constrained source agrees with the already constructed scalar
curvature map, including the frozen real component normalization.

This proves one ambient BLOCK extension, not the full ambient scalar
operator and not supersymmetry intertwining on unconstrained input.

## 1. Coordinates and constant tensors

Write omega for the top scalar theta monomial and identify spinor-three
coordinates with

```
a wedge b wedge c |-> partial_a partial_b partial_c omega.
```

The degree is theta 29. Brackets below are displayed as unnormalized
three-term alternating sums, so no hidden factor of three enters.
Let Phi be the exact map from the earlier gravitino parameter certificate:

```
Phi_mn(epsilon,H_4)=15 K_mn+5(Gamma_m V_n-Gamma_n V_m)-2 Gamma_mn W,
W=sum_I H_I Gamma^I epsilon,
V_m=sum_(a<b<c) H_mabc Gamma^abc epsilon,
K_mn=sum_(a<b) H_mnab Gamma^ab epsilon.
```

Define

```
Y(a,b,c)=Phi(a,b^T C Gamma_4 c)
        -Phi(b,a^T C Gamma_4 c)
        +Phi(c,a^T C Gamma_4 b),

Z_mnp(a,b,c)=a (b^T C Gamma_mnp c)
           -b (a^T C Gamma_mnp c)
           +c (a^T C Gamma_mnp b).
```

Y is already a gamma-traceless two-form-spinor. Z is a three-form-spinor.
All gamma and charge-conjugation conventions are the pinned ones used
in the physical component and polynomial descendant certificates.

## 2. Gamma-trace projections

Let t be gamma wedge and g gamma contraction. On spinor-valued p-forms,
`g t=(11-2p)I+t g`. The standard finite projections therefore give

```
Pi_2=I-t g/9+t^2 g^2/180,
Pi_3=I-t g/7+t^2 g^2/112-t^3 g^3/3024.
```

For the gamma-traceless Y,

```
9 Pi_2(slash(p)Y)=9 slash(p)Y-2 gamma_wedge i_p Y.
```

The three-form projector has the convenient ordered-component numerator

```
504 Pi_3(Z)_abc
 =504 Z_abc
  -72 [Gamma_a(gZ)_bc-Gamma_b(gZ)_ac+Gamma_c(gZ)_ab]
  +9 [Gamma_ab(g^2 Z)_c-Gamma_ac(g^2 Z)_b+Gamma_bc(g^2 Z)_a]
  -Gamma_abc g^3 Z.
```

The device verifies gamma-trace zero for this entire projected Z map on
all 4,960 spinor triples. The projection formula itself follows from the
displayed Clifford/exterior relation, not from a claim that an uncomputed
large projector matrix was rank-reduced.

## 3. Complete source join and normalization

At p=(1,1,0,...,0), let r,s run over the full sixteen-dimensional radical
basis and let a run over all 32 charge parameters. The comparison's
fermionic descendant is

```
F_C(a wedge r wedge s)=Q_curv(a) m(r,s).
```

The source identity follows because radical contractions with the
translation bilinear vanish: `Q(a)D(r)D(s)omega` is exactly the displayed
three-derivative scalar component, with no higher-theta correction.

Let T be six times the target curvature descendant, calculated independently
from the polynomial flux tensor and the covariant four-form seed. Define

```
A=9 Pi_2(slash(p)Y),
B=504 i_p Pi_3(Z).
```

The frozen integer identity checked by the final suite is

```
4 A + 25 B = 420 T.
```

Since T=6 F_C on this source, division gives exactly
`F_C=Pi_2(slash(p)Y)/70+5 i_p Pi_3(Z)`.

The test includes every one of the 3,840 redundant source columns and
every one of the 1,760 two-form-spinor outputs: 6,758,400 component
entries. Signed-permutation support compression is checked explicitly;
it does not omit spinor output rows.

The first-channel-only guess failed. Projecting its gamma trace alone
also failed, with 29,568 residuals. Adding the independent projected
three-form contribution gives ZERO residuals with the fixed coefficients.
Changing coefficient 4 to 5 produces 33,888 residuals; changing 25 to 24
produces 28,512. Thus the two contributions are both needed in this formula.
This is a positive construction, not a claim that all possible ambient
operators have been classified.

## 4. Why this is a global constrained identity

Both sides are Lorentz-covariant polynomial tensors. The complete tested
source spans `S tensor Lambda^2 E` at the pinned point, including the
radical-three relations, not just selected physical polarizations.
Spin transport therefore proves equality over the entire nonzero complex
null orbit. The maps on polynomial radical generators agree over R by
torsion-freeness. Their restrictions to saturated C agree by the same
unique-extension argument used in the global descent proof.

This is a covariant proof based on a complete fibre join, not a claim
that a handful of momentum samples establishes a polynomial identity.
The formula on unconstrained spinor-three input is polynomial, but its
image there need not be the on-shell physical curvature module.

## 5. Finite theta support for the remaining extension problem

The normalized antisymmetric Clifford words satisfy

```
Q_[a1...ak] omega=partial_a1 ... partial_ak omega.
```

Symmetric translation-form contractions cancel under antisymmetrization.
The same holds after two radical factors. On the physical quotient every
antisymmetric word of length greater than sixteen vanishes. Hence this
particular scalar comparison is zero below theta level 14. The constrained
source has no levels above 30. Only levels 14 through 30 can contribute.

The theta-30 four-form block has the immediate constant extension
`a wedge b -> a^T C Gamma_4 b`; the other curvature sectors at that level
are zero. The present result extends theta 29. The next nontrivial test
is the two-charge, theta-28 bosonic block. This finite support statement
is source-specific, not a universal parent or off-shell cutoff.

## Receipts and exported operator data

Source: `cuda/scalar_theta29_curvature_extension.cu`.
Receipt directory: `results/scalar_theta29_curvature_extension_v1`.

Payload header `TH29EXT1`, then row-major Step arrays, each Step containing
two int32 values (output spinor index and signed coefficient):

1. Y[55,4960];
2. 504 Pi_3(Z)[165,4960];
3. joined A[55,32,120];
4. joined B[55,32,120];
5. joined T[55,32,120].

The final queue passed full memcheck, full custom-kernel racecheck, and two
identical ordinary replays. CPU work is orchestration and artifact handling;
all tensor construction, fitting diagnostics, and final fixed-coefficient
checks are CUDA integer operations. Only the FIXED identity is the final
acceptance gate; exploratory fitted ratios are not substituted for it.
