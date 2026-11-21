# Explicit finite polynomial-ring resolution of the physical fermion module

September 12, 2026. The target is the fixed on-shell physical fermion
module M_F. This is its finite T-free resolution, where T=k[p_0,...,p_10].
It is not a finite resolution over R=T/(p^2), and is not an off-shell
extension of M_F.

## 1. The actual maps

Write delta=i_(p sharp), epsilon=p wedge, and S for the 32-dimensional
spinor representation. Let Pi_2 be the already certified gamma-traceless
projector on Lambda^2 V tensor S. Put

```
t=gamma exterior multiplication,
g=gamma contraction,
Pi_3=I-t^3 g^3/5940 on Lambda^3 V tensor S.
```

The commutator [g,t]=11-2r on degree r gives g^3 t^3=5940 on S, so Pi_3
is a constant projector killing exactly t^3 S. Its image has dimension
5248. Both projectors use constant rational coefficients only.

Define constant parameter spaces

```
V_0=im Pi_2,                       dimension 1408,
V_1=im Pi_3,                       dimension 5248,
V_i=Lambda^(i+2) V tensor S, 2<=i<=9.
```

The finite complex is

```
0 -> T(-12) tensor V_9 -> ... -> T(-5) tensor V_2
  -> T(-4) tensor V_1 -> T(-3) tensor V_0 -> M_F -> 0,

L_0(Y)=epsilon slash(p) delta Y modulo p^2,
d_1=Pi_2 delta|V_1,
d_2=Pi_3 delta|V_2,
d_i=delta, 3<=i<=9.
```

All higher differentials are linear polynomial operators. The complete
Betti sequence is

```
1408,5248,10560,14784,14784,10560,5280,1760,352,32.
```

The maps are exported in factored form, with explicit constant bases
below, not as huge dense coefficient arrays.

## 2. Exact reduction of the spinor multiplicity

For an ordered form index I let S_I=Gamma_lower(I), and change the spinor
coordinates separately in each form component by Y_I=S_I y_I. Each S_I
is an invertible signed permutation in the pinned representation. For
a in I, ordinary contraction has the transformed coefficient

```
S_(I minus a)^-1 [eta_a (-1)^position(a,I) S_I]
    = (-1)^(|I|-1) Gamma^a.
```

The GPU checks this identity for every exterior basis mask, every occupied
axis and every spinor coordinate. It also checks every inverse S_I.
These identities follow directly by moving Gamma_a through the ordered
Clifford word, so they specify all Koszul tail maps in this basis.

The actual exported physical projector 90 Pi_2, after this basis change,
is exactly the scalar matrix P times the spinor identity, with

```
P_IJ=90 delta_IJ-10 |I intersect J|+2, |I|=|J|=2.
```

All 96,800 signed-permutation columns are checked against that formula;
the reduction does not discard 31 untested spinor coordinates. The
existing rank and gamma-trace theorem for Pi_2 thus applies to this actual
small matrix, not an independently guessed projector.

On triples, t^3 S becomes the constant vector across all 165 form indices.
Indeed, (t^3 xi)_I=6 Gamma_lower(I) xi. Also, g^3 t^3=5940, and applying
the reverse Clifford word gives

```
Pi_3 in rotated coordinates = I-J/165,
```

where J has every entry equal to one. This is the projection onto
sum_I y_I=0. It acts independently on the 32 spinor coordinates.

## 3. The polynomial complex identities

The first map kills t^3 S. In the rotated coordinates, for each momentum
axis a its value on a constant triple vector is Gamma^a times

```
sum_(K:|K|=2, a not in K) P_IK/90.
```

This scalar sum is zero. The GPU verifies it for all 55 output pairs
and all eleven axes. It also follows from P annihilating the vertex-edge
incidence space described below. Thus Pi_2 delta t^3=0 globally.

Consequently

```
d_1 d_2 = Pi_2 delta (I-t^3 g^3/5940) delta = 0,
d_2 d_3 = Pi_3 delta^2 = 0,
d_(i-1) d_i = delta^2 = 0, i>=4.
```

For the augmentation use the established full polynomial projector identity
from `adynkra-11d-polynomial-gravitino-descendant-20260912.md`:

```
epsilon N delta Pi_2 Z
 = epsilon N delta Z -(q/9) epsilon gZ
   -(1/9) epsilon t N delta gZ +(q/90) epsilon t g^2 Z.
```

Substitute Z=delta W. The first term vanishes by delta squared equal to
zero, and delta g delta=0 since gamma and ordinary contractions
anticommute. The remaining terms are divisible by q. Therefore
L_0 d_1=0 in M_F over R. This is a polynomial argument for the actual
physical map, not a numerical null-fibre check.

## 4. No missing constant generators at either modified step

Consider the recovery operator sum_a e_a wedge Pi_2 i_a on triple-spinors.
After the exact basis change, its matrix multiplied by 90 is

```
A_IJ=270 delta_IJ+12 k-10 k^2, k=|I intersect J|.
```

For clarity, this is derived from the joined P by summing
P_(I minus a),(J minus a) over the common axes a; it is not merely assigned
an anticipated spectrum. The device performs that sum and verifies the
closed formula on every entry. It then checks the full integer identity

```
(270 I-A)(130 I-A)(22 I-A)=4680 J.
```

If d_1 y=0 for a constant y in im Pi_3, then Ay=0. The left side on y
equals (270*130*22)y, while the right side vanishes since Jy=0. Thus y=0.
The first modified differential has exactly 5248 independent constant
generator columns. Together with Pi_2 delta t^3=0, this also identifies
the complete constant kernel on unprojected triple-spinors as t^3 S.

Similarly, on quadruple-spinors the recovery operator
sum_a e_a wedge Pi_3 i_a, multiplied by 165, is

```
B_IJ=660 delta_IJ-|I intersect J|.
```

This follows by summing (165 delta-1) over common removed axes. The device
checks the exact full matrix identity

```
(660 I-B)(576 I-B)(180 I-B)=0.
```

Its nonzero constant term shows B is invertible. Hence d_2 has no constant
kernel, on all 10560 quadruple-spinor columns. The two matrix identities
provide polynomial left inverses, with constant denominators, if desired.
For i>=3, sum_a e_a wedge i_a=(i+2)I directly proves constant-column
independence of the ordinary Koszul differential.

All scalar matrix products are computed exactly on the GPU. Signed int64
is ample: entries of the factor matrices have magnitude below 1320,
dimensions are at most 330, and even the conservative bound
330^2*1320^3 is less than 2^63. No floating-point rank is used.

## 5. All-degree exactness and minimality

The finite-regularity theorem identifies M_F with its complete polynomial
section module and proves that its minimal T-free resolution is linear,
of projective dimension nine, with precisely the Betti sequence in section 1.

Start with the already established surjective augmentation L_0. Its first
kernel is generated in degree four by 5248 independent generators. The
columns of d_1 lie in that kernel and are independent by section 4, so
they span the complete degree-four kernel and generate it in every degree.
Inductively, after an exact minimal partial resolution, uniqueness of
minimal resolutions and linearity give the dimension and generating degree
of the next kernel. Each displayed d_i has that many independent constant
columns and has zero composition with its predecessor. It therefore
generates the full next kernel. The projective-dimension bound terminates
the resolution after d_9, with no later kernel.

This argument uses the proven regularity and actual maps together. It
does not mistake an equality of representation counts for exactness.
Every matrix entry is linear, so the resolution is minimal.

## 6. Explicit minimal constant bases and map factors

The rotated two-form image is the kernel of the unsigned vertex-edge
incidence matrix of the complete graph on eleven axes. Take as pivot
edges (0,a), a=1,...,10, and (1,2). The remaining 44 edges are free.
For a free edge (a,b), its basis vector has:

* coefficient +1 on (a,b), and -1 on (1,2);
* coefficient 1 minus its incidence at 1 on (0,1);
* coefficient 1 minus its incidence at 2 on (0,2);
* minus its incidence at c on (0,c), c>=3;
* zero elsewhere.

Let E_2 be this 55 by 44 integer embedding and R_2 select the free edges.
The device verifies vertex incidence times E_2 is zero,
R_2 E_2=I, P E_2=90 E_2, and E_2 R_2 P=P. Thus this is an explicit
minimal basis for the actual gamma-traceless parameter space, with no
numerical pivot search.

For triples use the 164 basis vectors e_I-e_last. Let E_3 be this embedding
and R_3 select the first 164 coordinates. Then R_3 E_3=I and E_3 R_3 is
the identity on the zero-sum subspace. Tensor both bases with S.

Let D_r be the rotated contraction from r-forms to (r-1)-forms, whose
nonzero coefficient on removing a is (-1)^(r-1) Gamma^a. The actual minimal
coordinate maps are now completely specified by

```
d_1 = R_2 (P/90) D_3 E_3,
d_2 = R_3 (I-J/165) D_4,
d_i = D_(i+2), i>=3.
```

The target augmentation first applies the physical basis change S_I E_2
and then the existing L_0. These factors are a compact representation of
all differential coefficients, not just abstract existence statements.

## 7. Payload, validation, and scope

The `FERMRES1` payload stores statistics, the pinned-basis verification
structure, the eleven Gamma matrices as signed permutations, all 2048
Clifford form rotations, pair/triple/quadruple mask lists, P, A, B, the
44 free-edge indices, and E_2. The explicit E_3 and tail incidence formulas
above require no additional matrix solves. Source types fix the binary
layout and the runner binds its source hashes.

The device checks 425984 rotation and inverse identities, 96800 physical
projector columns, 605 first-kernel scalar identities, 27225 entries of
the first recovery polynomial, 108900 entries of the second, and 7865
minimal-basis identities. Changing the final factor by one produces
136125 nonzero control residuals. These are wrong-factor controls, not
wrong physical gamma-sign controls.

All mathematical construction and arithmetic execute on the GPU. The
Clifford basis change is a verified factor-32 reduction in redundant
spinor multiplicity for the constant matrix products. It does not imply
a factor-32 end-to-end wall-time improvement, since compilation, launches,
IO and hashing remain host work.

The runner binds the preceding 65 suites, full memcheck and synccheck,
ordinary replay and binary-payload identity. The proof above establishes
all-degree exactness; the integrity audit only verifies its associated
artifacts and dependencies.

Still missing are explicit q-nullhomotopies needed to turn this finite
T-resolution into the full R-free fermion resolution, the corresponding
Weyl-sector higher maps, and a compatible full supersymmetry homotopy
action. Resolving an on-shell module over T does not make its physical
fields off shell. No off-shell auxiliary completion or irreducibility
claim is made here.
