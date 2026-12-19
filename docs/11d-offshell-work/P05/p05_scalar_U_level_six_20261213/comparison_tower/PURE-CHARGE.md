# A zero-momentum charge test for smaller ordinary gauge presentations

Keep the assumptions of [UNIVERSAL](UNIVERSAL.md), including the ordinary
metric first symbols (no Lorentz or Weyl parameters), the nonzero
spinor-to-two-form parameter arrow and the reference resolution premise.
No finite projective dimension over the charge order is imposed. Use
complex representations and doubled orthogonal weights. Let M be the
strict field module after incoming gauge, before equations, **of generic
rank smaller than the ambient N** (5146 regular charge units). For a
highest spinor x put

    H(L) = ker Q_x / im Q_x on L/mL,     h(L) = dim H(L).

Then h(M) >= 690. The [Ward test](#a-ward-test) strengthens this to **946**
if an invariant graded pairing at zero momentum has radical exactly the
ordinary symbol image. These are necessary tests, not existence claims.
In particular a charge-acyclic complement in the sense of an acyclic
quotient by the ordinary symbols is impossible. This does not forbid
auxiliary fields that are eliminated by equations but are not acyclic
for this one charge.

## 1. The reference contributes 78

Use the four-term H-free incoming resolution of N reduced modulo m.
Perturb its differential d by t Q_x with the term signs making the two
odd maps anticommute. It is acyclic after inverting t: filter by the
bounded resolution index, where each individual charge complex is free
over the one-generator exterior algebra. In the t filtration page one
is momentum Tor and page two is its x-homology.

At positive indices 3,2 the charges vanish by spin type. At index 1
the only arrow goes from the spinor to the vector plus two-form by
[theta contraction](ARROW.md); the two-form component is nonzero.
Take x the empty exterior word in five modes. The transposed two-form
rows are the commutators of two Clifford generators on x, paired with
the input spinor. They span lengths 0,1,2, by the mixed pair, the parity
and creation pair, and two creations. Vector rows already lie there.
The rank is 16, leaving 98 - 32 = 66. Thus indices 1,2,3 contribute
66,11,1 respectively. The [integer check](pure.log) uses the actual
exterior model and includes a nonpure control.

Write X=(1,1,1,1,1) for the weight of x, and height for the sum of the
coordinates. A later differential of order r takes i to i+r-1 and
adds rX: r charges and r-1 inverse d steps. Between positive indices
this is impossible: initial height at least -5 and target at most 2
for r >= 2. Consequently all three positive terms must pair with
index zero and exhaust it. H(N) has their characters shifted by
-(i+1)X. In particular the bottom -20 has multiplicity one from
index 3; -15 has multiplicity one from the zero vector weight at
index 2 (the other heights there are -17,-13). Index 1 ranges from
-14 to -5. See [the complete histogram](shift.log).

## 2. Why a smaller field forces nonzero charge homology on the kernel

The comparison gives a T-split sequence 0 -> K -> M + F -> N -> 0
with F H-free, K T-free but not H-free. Here + denotes direct sum.
K/mK cannot be free over the exterior algebra E on the charges: lifts
of a basis would give an isomorphism by reduction between T-free modules.

For completeness, if every nonzero linear combination of generators
acted acyclically, the polynomial differential sum z_i Q_i on K/mK
would have homology supported at zero. Exact fibres split locally by
unit cancellation. This finitely generated graded homology would vanish
in high degrees. It computes Ext_E(k,K/mK), using the tensor product
of the one-generator periodic resolutions (or their divided-power
basis). Filtering finite modules by the simple module and shifting
dimension would give finite injective dimension. Over the finite
Frobenius exterior algebra this implies projectivity, hence freeness.
The nonacyclic projective locus is therefore closed, nonempty and
Spin-stable. Rotate a point to have nonzero highest component, then
take a highest-weight torus limit. This gives h(K)>0.

## 3. Moving the charge label, not the momentum

For z with all eleven vector quadrics zero, Q_z squares to zero over
the **whole momentum ring**. In an equivariant T basis of K the first
momentum derivatives of Q_z at zero act on its homology. They
anticommute there by second differentiation. Their anticommutators
with the constant charges Q_u are the scalar polarized forms 2B_i(z,u)
by first differentiation. All constant charges anticommute at zero.
Thus polar rank m yields m normalized creation and annihilation pairs,
and a matrix algebra of size 2^m. Explicitly, take constant charges
as annihilators, derivative partners as creators. Successive use of
a b + b a = 1 for each pair splits the space as the exterior algebra
of the creators times the joint annihilator kernel.

At x the polar rank is 6: gamma(V)x consists of lengths 0 and 1.
The annihilators are labels of lengths 5 and 4, weights -X and
-X+2e_i. Thus H(K)=Fock6 times P, where P is the vacuum, of dimension k;
creator heights are 5 and five copies of 3. The choices are stable
under SL5 and the central torus of the spin Levi. At z=x+t y for y the
word on the first three indices, both squares and the mixed vector
bracket vanish by weight. At t nonzero the rank is 9: five independent
creation images with length-one leading parts, one parity image and
three new contraction images of length two. All ten triples were checked.

Consider the t filtration of Q_x+t Q_y on (K/mK)[[t]]. It starts with
H(K) and stabilizes to the generic dimension: over the DVR separate
the free quotient by the kernel, then use Smith form for image inside
kernel. A pair with coefficient t^r disappears on page r. Each
d_r has weight X+r(wt(y)-X), from r applications of Q_y and r-1
lifts through Q_x. The torus acts with a compensating weight on t.
The six annihilators and their derivative partners lift to chain maps
with signs over the series ring: use the same constant labels and
the derivatives of Q_(x+t y). The anticommutators reduce to the same
pairings on every page by naturality. Thus d_r supercommutes with
all six pairs, acts on the vacuum and extends with the exterior sign.
Later vacua are weight subquotients of P. The stabilizer SL3 x SL2 of
the two coordinate blocks acts throughout.

The residual vacuum dimension is divisible by 8 by the nine generic
pairs. More precisely the residual SL3 x SL2 character is the generic
vacuum character times the exterior algebra of an extra triple (or its
dual). Indeed the derivative directions are momentum directions modulo
the kernel of gamma(-)z. The six directions persist and the extra three
are contractions in the first block. Choose invariant complements.
Cancel the common exterior character in the torus character domain.
Character comparison with the limiting page is valid weight by weight
for the stabilizer, by the same DVR calculation. In particular a
residual of size eight contains both the 3 and its dual.

## 4. Small vacuum sieve

For k <= 14, Weyl dimension leaves only 1, 5, dual 5, 10 and dual 10.
[Enumeration](ray.rs) checks Dynkin labels 0 through 2; monotonicity
and the dimension of each doubled fundamental cover larger labels.
Represent these weights by twice subset indicators of lengths 0 to 4
plus a common-coordinate shift per irreducible. To match d_r the
difference must be (1-2r,1-2r,1-2r,1,1), including the common shift.
Dropping that shift gives a necessary difference of 2r between the
two blocks. Among types that fit together only the following survive,
all at r=1:

* 1 to 10, or dual 10 to 1, at most rank one even with repeated
  singlets (only one participating weight in the 10).
* Dual 5 to 5, rank zero or two, as the two slots are SL2 doublets.

No later differential is possible. A rank-one arrow costs at least
11 slots and cannot leave a multiple of eight through size 14.
Rank zero could leave eight but no such inventory contains both SL3
fundamentals. Rank two requires both fives, leaving eight only at
size twelve. Thus k is even and either 12 or at least 16. The small
case is two singlets and the two fives. [Output](ray.log).

It follows that h(K) >= 768. Exactness on fibres and the long exact
charge sequence give

    h(M) = 64k + 78 - 2 dim D >= 64k - 78,

where D is the image of the connecting map H(N) -> H(K). No vanishing
of this map has been assumed.

## 5. An actual component consequence

Let W denote the ordinary 583 symbol image inside M/mM. First-symbol
naturality and the comparison isomorphisms force its charge action:
on V tensor spinor it is the symmetric gradient and exterior product
applied to the vector and two-form bilinears, with both coefficients
nonzero (the vector also follows from the dual Ext arrow in README).
It kills the bosonic symbols. Constants on the two output blocks do
not affect ranks. The [exact test](symbol.rs) gives individual ranks
51 and 100, stacked 121. Independently, in the covector basis U of
five creation slots, dual five slots and parity slot z, the two-form
image consists of exterior square U, z wedge U and the single mixed
trace. Wedging by all covectors gives 10+60 from exterior square U,
25 more from z wedge U and 5 more from the trace. On the wedge kernel,
the metric gains Sym^2 U (15) and z times U (5) from the z wedge U
slots. The trace with a dual slot must vanish by the component with two
dual slots. The remaining mixed metric entries from dual slots times
z wedge U are determined by the z times trace coefficient, by reading
z wedge U wedge dual. This last coefficient is available by cancelling
z wedge trace, and reads nontrivially on z-square. This gives 21 more
than the form rank.

Thus h(W)=583-242=341 and h((M/mM)/W) >= 349, by exactness, without
assuming the inclusion injects on charge homology. This is what the
bound rules out: in this category the extra fields cannot all disappear
in x-doublets. It is **not** a count of additional on-shell particles.

## A Ward test

Additionally assume a Spin-invariant pairing on the origin field fibre
with radical exactly W and with Q_x graded skew-adjoint (the equivalent
suspended sign also suffices). Then A=(M/mM)/W has perfect pairing and
its x-homology is self-dual with height centre zero: the orthogonal
complement of the image is the kernel. This hypothesis need not hold
for a strict representation without an action.

Suppose k=12. The nonzero order-one arrow and the full torus fix the
weights of the 5 and dual 5 to sX+2e_i and (s+1)X-2e_i respectively,
with s integral. To fix the singlets, take height on the **last two**
coordinates only. Both x and y have height two, so the DVR computation
still respects this grading on cycles modulo boundaries, with t inert.
The six old derivative directions have heights 2,2,2,2,0,0 and the
three new ones all 2. The residual vacuum therefore has multiplicities
1,3,3,1 at successive steps of two, up to a common shift. The two
surviving triples have heights 2s and 2s+2. Hence P has weights

    sX + { -X, 2e_i, X-2e_i, 2X }.

Return to total height. H(K) extends from 5s-5 to 5s+30. Write characters
in the height variable u. Let I be the image of H(W) in H(M). The two
exact sequences, with each connecting map raising height by five, give

    H(A) = H(K) + H(N) + u^(-5) H(W) - (1+u^(-5))(D+I).

Here D is supported in [-15,0] by section 1 and I within [-7,7] by
the symbol types. If s <= -3 the bottom of K at or below -20 survives
(the subtraction there from D removes at most H(N)); no opposite
height exists. For s >= -1 the top at or above 25 is unmatched.
Only s=-2 remains. At heights (20,15,-15,-20), respectively,

    H(K): 1,1,1,0     H(N): 0,0,1,1.

Neither W nor I can contribute there even after shifting. Pairing the
two extremes first forces D[-15]=0, then D[-10]=1. But the only
height -10 state in H(K) is the scalar creator applied to the -15
vacuum. Its conjugate annihilator, the length-five constant charge,
takes it back to that vacuum with unit coefficient. D is stable under
every constant charge by naturality of the connecting map (up to sign).
This contradicts D[-15]=0. [Check](shift.log) also drops the contraction
as a negative control, in which case the two equations admit (0,1).

Thus k >= 16, h(K) >= 1024, h(M) >= 946 and h(A) >= 605 under this
additional hypothesis. The argument excludes a minimal charge-homology
case, not all strict actions.

## Controls and scope

[Old minimal](OLD-MINIMAL.md) in four dimensions uses a different
spinor representation: the chiral pure lines have polar rank two,
not the six-to-nine deformation above. The [literal control](pure4.rs)
checks gauge-image stability, square zero and induced rank 12 on the
32-dimensional fibre for each of the four basis charges, giving h=8.
This is not the kinetic kernel dimension. No ordinary comparison is
being made by substituting four for eleven in a bound.

[Verifier](verify-pure.sh) uses integer arithmetic with overflow checks;
it tests the finite inputs, not the general lemmas as a formal proof.
The ambient N, ordinary origin 583, nonzero-null 256 and matched-image
defect 329273 have separate roles. No new selected-117 physical read,
change of the ordinary +2 versus raw -4 convention or strict off-shell
irreducibility decision follows.
