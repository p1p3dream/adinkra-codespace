# Polynomial supersymmetry on the free physical parameters

September 12, 2026. All statements are over the characteristic-zero
mass-shell ring R=k[p]/(p^2). The result is a finite polynomial parameter
realization of the physical quotient, with closure modulo the complete
explicit gauge image. It is not off-shell supersymmetry over k[p].

## 1. The four nonzero blocks

Write H=W_G plus W_F plus W_R for the constant parameter spaces of
dimensions 330,1408,1144, and L for their degree-two, degree-three, and
degree-four curvature maps. Let K be the complete linear gauge map in
`adynkra-11d-physical-cartan-gauge-presentation-20260912.md`.

Fix a supercharge spinor epsilon, and write bar(epsilon)=epsilon^T C,
N=slash(p), d=p wedge, delta=i_(p sharp). Gamma_(r) denotes the matrix-valued
r-form with ordered components Gamma_(a1...ar), in the pinned conventions.
Pi_2 is the complete constant gamma-traceless two-form-spinor projector.
The following four blocks define an odd polynomial operator Qhat_epsilon
on R tensor H:

```
A in W_G -> Y'=Phi(A,epsilon)/30 in W_F,

Y in W_F -> A'=-bar(epsilon) Gamma_(2) wedge (N Y) in W_G,
Y in W_F -> W'=-Omega(epsilon,Y)/3 in W_R,

W in W_R -> Y'=(1/2) Pi_2 Z in W_F,
Z_cm=p^b Gamma^d W_cm|db epsilon.
```

All other blocks vanish. Phi and Omega are the already certified constant
maps in the polynomial gravitino and graviton descendant documents. To
make their normalization explicit,

```
Phi_am=15 K_am+5(Gamma_a V_m-Gamma_m V_a)-2 Gamma_am W_clifford,
K_am=sum_(c<d) A_amcd Gamma^cd epsilon,
V_m=sum_(a<b<c) A_mabc Gamma^abc epsilon,
W_clifford=sum_(a<b<c<d) A_abcd Gamma^abcd epsilon,

T_ab|cd=bar(epsilon)Gamma_ab Y_cd+bar(epsilon)Gamma_cd Y_ab,
Omega_ab|cd=2T_ab|cd+T_ac|bd-T_ad|bc.
```

The first and third blocks have constant coefficients. The other two
have coefficients linear in momentum. Each output lies in its stated
constant parameter space. No momentum division or choice of null chart
is present.

The theorem is

```
L Qhat_alpha = Q_curvature,alpha L,
Qhat_alpha(im K) subset im K,
{Qhat_alpha,Qhat_beta}-2 B_alpha,beta(p) I has image in im K.
```

Here B is exactly the translation form of the previously certified
physical supercharge algebra. This is closure modulo the entire known
gauge image, not a relaxed replacement of strict L K=0.

## 2. The two constant blocks are already fixed

The original four-form seed is 2 d delta A. Its first-descendant identity
is delta psi_seed=N delta(Phi/15)+ordinary gravitino gauge. Our parameter
map L_G is d delta A, one-half that seed. Therefore the correct first
block is Phi/30, not Phi/15. Taking the ordinary curl removes the gauge
term and proves L_F(Phi/30)=Q_F L_G.

The second-descendant identity is

```
delta h_ab=-(1/3)p^c p^d Omega_ac|bd+ordinary metric gauge.
```

Taking the double curl proves the W_F-to-W_R block -Omega/3. The preceding
certificates establish all tensor symmetries, gamma traces, and coefficient
normalizations for these two identities, including their full polynomial
residual checks. They are reused rather than refitted.

## 3. Fermion to four-form: a linear polynomial lift

The pinned curvature transformation is

```
Q_G(C_psi)=-bar(epsilon) Gamma_(2) wedge C_psi,
C_psi=d N delta Y.
```

The Clifford identities give

```
delta Gamma_(2)=N Gamma_(1)-d I,
N Gamma_(1) N=-q Gamma_(1)+2d N,  q=p^2.
```

Apply delta to Gamma_(2) wedge N Y. Its two terms are
(delta Gamma_(2)) wedge N Y and Gamma_(2) wedge N delta Y.
After applying d, the first is -q d Gamma_(1) wedge Y; its remaining
term contains d twice and vanishes. Hence

```
L_G[-bar(epsilon)Gamma_(2) wedge N Y]
 =Q_G L_F(Y)+q bar(epsilon)d Gamma_(1) wedge Y.
```

This proves the desired identity over R for every parameter Y, without
an inverse differential operator. The device separately checks the exact
pinned sign on every gamma-traceless ambient input and every determining
four-form output row.

## 4. Weyl to fermion: projection does not change the physical curl

For a Weyl parameter put h_md=p^c p^b W_mc|db and
Z_cm=p^b Gamma^d W_cm|db epsilon. Pair antisymmetry gives

```
N delta Z_m=-N Gamma^d h_md epsilon.
```

The metric representative is transverse and traceless. The pinned pure
metric variation is therefore

```
delta psi_m=-(1/2)N Gamma^d h_md epsilon.
```

It remains to justify the gamma-traceless projection on Z. Let g be gamma
contraction and t gamma exterior multiplication. The Weyl trace and
Bianchi identities give

```
delta gZ=Gamma^c Gamma^d h_cd epsilon=0,
g^2 Z=0.
```

The established projector identity on an arbitrary two-form-spinor is

```
d N delta Pi_2 Z
 =d N delta Z -(q/9)d gZ
  -(1/9)d t N delta gZ +(q/90)d t g^2 Z.
```

Thus d N delta Pi_2 Z=d N delta Z modulo q. Together with the preceding
normalization this proves L_F((1/2)Pi_2 Z)=Q_F L_R(W).

All four intertwining identities are now global polynomial identities
over R. The two new finite witnesses also follow the independent route:
check the complete parameter inputs at a fixed nonzero null momentum,
then use Lorentz covariance, the transitive complex null orbit, and the
torsion-free ambient curvature module. They are not sampling arbitrary
noncovariant polynomial functions.

## 5. Gauge preservation and closure

The already proved exact sequence is

```
free gauge parameters --K--> R tensor H --L--> Pbar -->0.
```

Applying L to Qhat_alpha K gives Q_curvature,alpha L K=0, so gauge
transformations remain gauge. Applying L to the supercharge anticommutator
and using physical closure gives zero. Exactness therefore proves closure
modulo im K globally, not merely at nonzero momentum.

No direct product of all 528 lifted supercharge pairs is claimed as a
new numerical certificate. The conclusion follows from the four global
intertwining identities, the previous physical closure certificate, and
the complete gauge-presentation theorem. The following formula makes
polynomial gauge factors explicit if desired.

## 6. An explicit finite polynomial gauge-factor operation

This operation is degreewise k-linear, not an R-linear splitting of K.
Applying it to the finitely many columns of a polynomial map and extending
R-linearly produces a polynomial matrix factorization through K.

For one parameter irrep W_lambda and homogeneous coefficient degree r>=1,
work on T_r=R_r tensor W_lambda. Identify R_r with traceless symmetric
tensors; in the degrees needed here r is at most two. Let C_total be the
ordinary total Lorentz Casimir on this constant finite-dimensional space,
and define

```
E_r=4[c(lambda+r e_1) I-C_total],
M_r=4 c(lambda+r e_1),
h_M(t)=[1-product_(j=1,...,M)(1-t/j)]/t.
```

The numerator has zero constant term, so h_M is a polynomial, including
at t=0. All its denominators are fixed nonzero constants. Highest-weight
maximality shows that E_r is zero precisely on the Cartan component and
has positive integer eigenvalues at most M_r on its complement: all
B_5 Casimir values have denominator dividing four. Hence

```
E_r h_(M_r)(E_r) v=v
```

for every relation v in ker(L)_r. No decomposition multiplicities or
uncomputed regularity bound enter this formula.

Let theta_r:T_r -> R_(r-1) tensor V tensor W_lambda be normalized
polarization of the harmonic coefficient tensor, so multiplication after
theta_r is the identity. The collective cross Casimir gives

```
K theta_r=E_r/(4r).
```

Indeed the collective vector/parameter cross term is the sum over the r
vector factors. Normalized polarization selects its average, so
K theta_r=2lambda_1 I-(2/r)Omega_collective. This equals the displayed
Casimir expression because c(r e_1)=r(r+9).

Therefore the completely specified operation

```
H_r(v)=4r theta_r h_(M_r)(E_r) v
```

satisfies K H_r(v)=v on every homogeneous relation. In degree zero the
relation space is zero, so take H_0=0. Harmonic projection and polarization
are constant finite tensor operations, not division by p or p^2.

Apply H_r componentwise to the columns of Qhat_alpha K to obtain an
explicit factored gauge-parameter action Qhat^(1)_alpha satisfying

```
Qhat_alpha K=K Qhat^(1)_alpha.
```

Apply it to the columns of
D_alpha,beta={Qhat_alpha,Qhat_beta}-2B_alpha,beta I to obtain the explicit
factored closure homotopy

```
D_alpha,beta=K H_alpha,beta.
```

These are formulas for finite polynomial operators, not materialized dense
matrices. For closure, diagonal blocks have coefficient degree one and the
possible W_R-to-W_G block has degree two. The opposite constant
W_G-to-W_R defect is zero because that parameter map has no constant
kernel. For the gauge action all blocks also have degree at most two.
Thus only finitely many constant Casimir polynomials are needed. This
construction does not assert a full higher gauge-for-gauge or BRST
resolution.

## 7. GPU implementation and controls

`cuda/physical_parameter_susy_lifts.cu` reads the pinned gamma and charge
matrices, the cleared gamma-traceless and Weyl projectors, and the complete
physical parameter-map payload PHYSGEN1.

For F-to-G it checks all 84 determining four-form rows, all 55 ambient
input pairs, all 32 input spinors, and all 32 charge coordinates. There
are 147840 column checks, each with a full 32-component comparison.
For W-to-F it checks all 9 determining curl rows, all 3025 ambient Weyl
input columns, all 32 charges, and all 32 output spinors: 871200 column checks.
The maximum-coverage inputs are constant projector images, so this covers
the complete parameter spaces, not selected physical input states.

The first prototype has zero residuals and 24192 and 14400 nonzero
wrong-leading-factor controls. The W-to-F calculation stores only the
11900 nonzero charge-independent coefficients of p^b W_cm|db, with a
maximum of 20 per input column. A checked 32-slot sparse capacity replaces
the initial 128-slot capacity. This avoids repeatedly scanning 605 potential
pair/axis entries per output. Warp reductions aggregate counts without
shared memory. Both comparisons accumulate all 32 output coordinates and
do not assume that sums retain signed-permutation support.

All mathematical arithmetic is GPU-resident. Host operations are input
loading, compilation, orchestration, serialization, and provenance hashing.
The sealing runner requires full memcheck, synccheck, checked zero shared
memory on every launched kernel, and identical ordinary report/payload
replays. Earlier polynomial proofs supply the two constant blocks; the
new witness supplies the two linear blocks. The global proof above, not
a finite list of momentum evaluations, establishes the stated category.

## 8. Exact endpoint

The smaller free parameter construction now has polynomial curvature
maps, complete explicit first gauge maps, and polynomial supersymmetry
lifts with closure modulo that complete gauge image. Its quotient is the
entire fixed physical module Pbar, identified with C/ker F_C.

It remains on shell. This does not construct off-shell auxiliary fields,
make the raw scalar superfield irreducible, or supply the unrestricted
free gauge resolution of the original scalar source. The distinction
between saturated physical irreducibility and literal polynomial-module
simplicity remains unchanged.
