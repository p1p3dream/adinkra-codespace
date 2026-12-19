# A complete polynomial presentation of the physical four-form sector

September 12, 2026. Characteristic zero, with the pinned metric (-,+,...,+).
This theorem concerns modules over the mass-shell ring, not off-shell fields.
The accompanying GPU receipt checks conventions, exact normalization, and
fibre witnesses. The global completeness proof is the algebra below.

## 1. Statement

Put T=k[p_0,...,p_10], q=p^2, R=T/(q), Omega^r=R tensor Lambda^r V.
Let epsilon=p wedge, iota=i_(p sharp), and G_r=ker epsilon intersect ker iota.
Then there is a graded free presentation

```
R(-3) tensor (Lambda^3 V plus Lambda^5 V)
    --K=(epsilon,iota)--> R(-2) tensor Lambda^4 V
    --P=epsilon iota--> G_4 --> 0.
```

There are 330 minimal generators of degree two and 627 minimal first
relation generators of degree three. At every nonzero null momentum,
rank P=84 and rank K=246. The presentation is exact as R-modules, including
localization at the origin. Tensoring with the residue field is not exact:
this does not identify G_4/mG_4 with the image of the zero matrix P(0).
No finite free resolution is asserted.

Moreover, every polynomial physical four-form section has a polynomial
scalar radical-pair lift with no inverse momentum. This closes the pure
four-form part of the origin defect, not its Weyl or fermionic parts.

## 2. Two elementary exactness tools

Over T, epsilon^2=iota^2=0 and epsilon iota+iota epsilon=q. Therefore
D=epsilon+iota obeys D^2=q on the direct sum of all exterior degrees.
Over R its two-periodic parity complex is exact. Indeed, lift Dx=0 to
Dx=qy over T; multiply by D and cancel the nonzero divisor q to get x=Dy.
This proof respects polynomial coefficient grading: a homogeneous cycle
of coefficient degree d has a preimage of degree d-1. For d=0 it is zero.

The eleven coordinate functions form a regular sequence in T, so their
contraction Koszul complex has homology k in degree zero and zero in
positive degrees. This standard implication is
[Stacks Project, Lemma 15.31.2](https://stacks.math.columbia.edu/tag/062F).
Apply the homology sequence to multiplication by q on that free complex.
Since q acts trivially on k, the reduced complex over R has

```
H_j(iota)=0 for j>=2,
H_0(iota)=k, represented by 1,
H_1(iota)=k, represented by p (coefficient degree one).
```

The last representative follows from iota(p)=q over T and the connecting
map. Metric exterior duality gives

```
H^j(epsilon)=0 except j=10,11,
H^10(epsilon)=k, represented by iota(vol), degree one,
H^11(epsilon)=k, represented by vol, degree zero.
```

These exceptional classes will be removed explicitly, not ignored.

## 3. Harmonic forms of degrees four and five

We prove G_r=im(epsilon iota) for r=4,5. The reverse inclusion follows
immediately from the exterior relations over R.

Let g be a homogeneous harmonic r-form of coefficient degree d. Exactness
of D gives g=Dh with h of opposite exterior parity and coefficient degree
d-1. Degree zero is impossible. Degree one is also impossible: h is then
constant, and every unwanted degree-j output says, for every covector v,

```
v wedge h_(j-1) + i_(v sharp) h_(j+1)=0.
```

There are no linear polynomial relations modulo the quadratic q. Contract
these coefficient equations and sum over a metric-dual coordinate frame:
the second term cancels by antisymmetry and the first is
(12-j)h_(j-1). Wedge and sum similarly gives (j+1)h_(j+1).
For r=4, the unwanted outputs j=2 and 6 force h_3=h_5=0;
for r=5, outputs j=3 and 7 force h_4=h_6=0. Thus g=0.

Now d>=2. We may change h by D times any form without changing Dh.
For r=4, write h=h_1+h_3+h_5+h_7+h_9+h_11.
The scalar output forces iota h_1=0, so h_1=iota a_2+c p,
where the only possible nonzero homology coefficient c is constant.
Subtract D(a_2+c), clearing h_1. Since h_11 has positive coefficient
degree, write h_11=epsilon b_10 and subtract D b_10. The remaining
unwanted degree-ten output gives epsilon h_9=0; remove h_9 by D b_8.
Likewise remove h_7 by D b_6. The remaining h_3+h_5 obeys

```
iota h_3=0, epsilon h_5=0,
h_3=iota a_4, h_5=epsilon b_4,
g=epsilon iota(a_4-b_4).
```

For r=5, start with h_0+h_2+h_4+h_6+h_8+h_10. Positive-degree
h_0 is iota a_1; remove D a_1. Then iota h_2=0, so remove
h_2 by D a_3. The top output gives epsilon h_10=0; write
h_10=epsilon b_9+c iota(vol), and remove D(b_9+c vol).
Next remove h_8 by D b_7. Finally h_4=iota a_5 and
h_6=epsilon b_5, giving g=epsilon iota(a_5-b_5).
All parameters have the required homogeneous degree d-2. This also proves
that there are no additional origin-supported harmonic generators.

## 4. Complete first relations and minimality

If P H=0, epsilon H is a harmonic five-form because
 iota epsilon H=qH-epsilon iota H=0. By the preceding result,
epsilon H=epsilon iota T for some five-form T. Hence
 epsilon(H-iota T)=0. Vanishing H^4(epsilon) gives
H-iota T=epsilon S for a three-form S. Thus ker P=im K globally.
Also P K=0 follows directly from the exterior identities modulo q.

There are no degree-zero or degree-one elements in G_4. The 330 constant
four-form parameters give independent degree-two generators: if
P H=q A for constant four-forms H,A, compare component I and monomial
p_b^2 with b outside I. Its left coefficient is zero, forcing A_I=0.
The p_a^2 coefficient with a in I is eta_aa H_I, forcing H_I=0.
Thus these degree-two generators are minimal.

There is no constant relation. The constant parameters of K are linearly
independent as linear polynomials: from v wedge S+i_(v sharp)T=0 for all
v, contracting and summing forces 8S=0, while wedging and summing forces
5T=0. Hence all 627 first relations are minimal. Higher relations exist
and are outside this first-presentation claim.

## 5. Covariant scalar lift

Use ordered four-form indices I and antisymmetric spinor pairs alpha<beta.
With N=slash(p), define constant tensors

```
H_(I;alpha,beta)=(C Gamma_lowerI)_(alpha,beta),
Q_(I;alpha,beta)=(Gamma_upperI C^-1)_(alpha,beta).
```

Antisymmetric contraction and the Clifford trace give

```
sum_(alpha<beta) H_(J;alpha,beta) Q_(I;alpha,beta)=-16 delta_JI.
```

The trace sign is important: antisymmetric entry pairing is minus one-half
the matrix trace. The full GPU contraction checks every entry of this
330-by-330 identity. The Euclidean Gram is +16 I, but its transpose is
not substituted for the covariant dual Q.

The earlier polynomial null-seed certificate proves coefficientwise

```
N^T H_(4) N = -q H_(4)+2 epsilon iota H_(4).
```

For any polynomial four-form parameter A, set

```
phi_(alpha,beta)=-(1/32) sum_I Q_(I;alpha,beta) A_I,
u=sum_(alpha<beta) phi_(alpha,beta) D_alpha D_beta in J^2 subset C,
D_alpha=Q_source(N e_alpha).
```

The established scalar comparison on radical pairs now gives
F_C(u)=(0,epsilon iota A,0). All denominators are nonzero constants.
Combined with section 3, every element of G_4 has such a polynomial lift.
The map from parameters need not descend to a section into C: relations
may give nonzero scalar gauge elements. It does descend into C/ker F_C.

If Pbar denotes the polynomial sections physical on the punctured cone,
its pure four-form summand is exactly G_4. The defining closed/co-closed
identities extend through the origin because R is a domain. Thus the pure
four-form summand of Pbar is contained in M=im F_C. Full M=Pbar remains
unproved here, as do an unconstrained scalar gauge presentation and any
auxiliary/off-shell completion.

## 6. Exact computational boundary

`cuda/fourform_polynomial_generator_join.cu` checks:

- all 163,680 entries of each constant tensor and both antisymmetries;
- all 108,900 dual contractions, with 330 normalization mutations;
- all 135,168 exterior Clifford coefficient tests, with 2,048 wrong-sign
  time-axis controls, proving the implementation of D^2=q coefficientwise;
- all entries of P (330-by-330) and K (330-by-627) at p=(1,1,0,...,0);
- all 206,910 entries of P K and a full rank-84 factorization of P;
- explicit signed-unit 84-by-84 and 246-by-246 pivot minors, with 330
  diagonal mutations. The composition and minors force rank K=246.

The selected P columns are e_1 wedge Lambda^3(screen), with selected rows
e_0 wedge Lambda^3(screen). The K columns are contractions of
 e_1 wedge Lambda^4(screen), wedges of e_0 wedge Lambda^2(screen), and
wedges of Lambda^3(screen); select respectively transverse, double-null,
and e_0-only output rows. Their diagonal is +1,-1,+1.

These fibre checks are implementation witnesses, not the global proof.
All numerical entries, contractions, combinatorial indices, minors, and
factorizations are computed on the GPU with exact small integers. Host
work is compilation, orchestration, IO, serialization, and hashing.
K entries have absolute value at most one and P at most two, so every
330-term composition fits signed 32 bits. Tensor contractions have at most
496 terms of absolute value one. No floating point or CPU algebra fallback
is used. All kernels have checked zero shared memory and unique output
ownership or atomic counters. The sealing runner requires full memcheck,
synccheck, and two identical ordinary report/payload replays.
