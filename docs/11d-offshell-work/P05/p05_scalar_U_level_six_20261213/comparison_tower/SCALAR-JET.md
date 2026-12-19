# The one-flip 302016 fails at the vertex: twelve versus eleven

Under the comparison, Cartan-ring and linearity hypotheses of
[PENCIL](PENCIL.md) and [SATURATION](SATURATION.md), take the isolated
302016 second row on the Cartan differential G. Its image **is not
free over the local momentum ring**. This is not a generic-rank
argument. In fact the row removes a large part of the generic image.
The obstruction is a one-copy deficit in the invariant sector at zero.

## 1. What freeness would force

Write A_j = B_j tensor exterior theta for the Cartan terms. Use
ordinary representations throughout (not alternating supercharacters).
Restriction of the ambient cubic cover onto A_3 is surjective, and
the unique output factors through the Cartan intermediate by ORDER2.
Let L be the kernel on A_3 of this two-letter operator. A free image
would make L a summand over the momentum germ. Its fibre L0 would
therefore embed into A_3(0); every element would lift over the base.

Write H_j for the **Cartan** zero-momentum cohomology and d for the
zero-momentum differential. Write X for the 68804-dimensional
D5 kernel in [PENCIL](PENCIL.md) per simple and F for the 65536
opposite Clifford factor. The generic cohomology in degree three
is two copies of F: it has dimension 131072 by the cited Cartan
comparison, and the connected semisimple stabilizer Spin(10) has
no nontrivial two-dimensional representation on the multiplicity.
Degrees zero, one and two are generically exact. Hence on a non-null
ray, as Spin(10) characters,

    Res L0 = Res(A_2 - A_1 + A_0) + F tensor (X + 2).

Indeed take the kernel of G and then the additional kernel in im G.
Flatness of L transports the character for the ray stabilizer:
use the torus weight summands, each free over the ray. Here F is
used **only** on the generic fibre. No Clifford splitting at zero
is being asserted.

The Spin(11) scalar of a representation V is **not** the Spin(10)
scalar. It is recovered exactly by applying the following functional
to the restricted character:

    s = sum from j=0 to 5 of (-1)^j mult(exterior^j 10),
        using just one of the two middle halves at j=5.

Indeed by orthogonal interlacing the only nontrivial B5 weights
which can contribute are (a,1^b,0,...) in ordinary units, integer
a>=1 and 0<=b<=4. They contribute once at b and once at b+1, even
for b=4 with the specified middle convention. The trivial type
contributes just at zero. This proves the formula by linearity,
without supposing any individual summand on the right extends.
[Character reader](scalar_count.rs) gives on F tensor (X+2)

    36 - 46 + 114 - 198 + 207 - 100 = 13.

It uses the complete exterior half-spin character of F from one_flip,
not just the detected part. For each vector power it adds its weights
to the shifted highest weights of F, folding by the signed D5 Weyl
rule, and pairs with X+2. Both middle halves have equal multiplicity
by sign symmetry of F and X, so the full middle gives 200.
The weight-addition rule is multiplication of the alternating Weyl
numerator by an invariant character, with singular weights cancelling.

The scalar multiplicities of H_0,H_1,H_2,H_3 are respectively
1,0,0,2. For details see the [strand table](scalar_count.log).
At total degree n the term j is B_j tensor exterior^(n-j) theta.
The same shifted-weight computation for B5 gives no scalar in term
two through n=16. H_2 ends there: the regular Artinian section leaves
sixteen exterior letters, and lengths 16 and 15 at ghost two are
dual to lengths 0 and 1 at ghost four, both zero by generation and
the quadratic presentation. H_1 ends at n=4 by SATURATION; the
positive even scalar strands there have one scalar each at terms
zero and one, and d_0 is injective in positive exterior degree.
H_0 is the constants. The invariant Euler characteristic through
n=22 is zero, and there are no later classes by the same section.
Equivariant socle duality H_j dual to H_(6-j) as in CARTAN-MOVING
therefore gives the two H_3 scalars.

Explicitly, im d_0 = A_0 - H_0 in the representation ring,
im d_1 = A_1 - im d_0 - H_1, im d_2 = A_2 - im d_1 - H_2, and
ker d_3 = im d_2 + H_3. The kernel on L0 is the intersection
of this last space with L0, so its invariants are bounded above
by those of the full kernel by inclusion.
Since ker d_3 has character A_2-A_1+A_0-H_0+H_1-H_2+H_3,
subtracting even the entire kernel yields

    dim (d_3 L0)^Spin(11) >= 13 + 1 - 0 + 0 - 2 = 12.      (1)

## 2. What an invariant lift has to satisfy

Every invariant in d_3 L0 has an invariant preimage in L0 and an
equivariant first-jet lift in L, by complete reducibility on finite
jets. It suffices to lift modulo the square of the maximal ideal.
Its G-value w is a Cartan quartic annihilated by c_p(y) for all
y in E_x, by the one-flip identity in PENCIL, valid integrally.
Evaluate at x the empty mask. The value determines an invariant
quartic because the fourth power is cyclic. Its doubled weight is
(-4,-4,-4,-4,-4), it is killed by the four adjacent simple raises,
and the fifth short raise E satisfies E^5=0 on this value by the
lowest string. For the first derivative use the same constraints
on **Hom(momentum, exterior theta)** with its natural action.

Identify theta labels with spinors by the invariant skew form.
The contraction at y=a pairs with letter 31-a by the sign
sigma(a)=(-1)^popcount(a AND 21) in zero-based masks. Use the vector
operators P (parity), C_j (creation), A_j (annihilation), and
c_p(a)=contraction(a) minus wedge by gamma(p)a. A common scalar
or sign in the momentum term is absorbed in the first derivative.
At the empty point E_x consists of a=0,1,2,4,8,16. Thus the constant
value v uses only the 26 low letters of popcount at most three.
At theta degree d each bit occurs d/2-2 times. The scalar constraints
give the following upper counts [zero reader](scalar_zero.rs),
[log](scalar_zero.log):

    d      6  8 10 12 14 16 18 20 22 24 26
    cap    1  1  1  2  1  1  1  1  1  1  1

There are no odd degrees by weight, and no smaller or larger
supports. For d=12 the order-one correction u(p) at degree 14
has the necessary form

    u(p) = low(p) + sum_a sigma(a) theta_(31-a) wedge gamma(p)a wedge v.

This follows by contracting the high letters one by one. Each
gamma(p)a is low. The remaining all-low part is arbitrary subject
to the representation equations. Other theta degrees of v cannot
supply this term. With E=C_5 P in one-based modes, the commutators
are [E,P]=2 C_5, [E,A_5]=-P and the rest zero. In particular the
last constraint on u is

    E^5 u(p) - 5 E^4 u([E,p]) + 10 E^3 u([E,[E,p]]) = 0,

where E on the right acts on the exterior factor. This is a fifth
power of a Lie raise, **not** a fifth momentum derivative.

## 3. The defect

[Integer calculation](scalar_jet.rs) constructs the low maps on
the parity, creation and annihilation summands from the highest
slots P,C_1,A_5 by adjacent lowering, with a minus on the dual
chain. The multiplicities are 6,15,7. Weight enumeration splits the
26 letters into halves. At repeated weights adjacent exchanges
carry the determinant sign (-1)^(d/2-2) on the equal indices,
in addition to exterior reordering within each spinor and among
theta letters. The simple raises are imposed by integer elimination.
The two leading values and 28 low corrections give **30 columns,
joint nullity one**, [log](scalar_jet.log).

[Independent audit](scalar_audit.rs) instead keeps all eleven
momentum slots together, reverses exterior order and acts on the
dual momentum labels directly. It starts with 40995 monomials,
397 permutation orbits and 33 Levi columns (five before the
zero-order short string, plus 28). It applies the actual raise five
times on the joint tensor. Modular nullity one at 32003 bounds
rational nullity above by one, since these are integral equations
and signed orbit coordinates. The nonzero leading part is a
control, not a rational existence inference. A changed momentum
sign in the dual action also gives nullity one, so **rank does
not diagnose that sign**. The commutator fixes it independently.
See the [audit log](scalar_audit.log).

Consequently at most one of the two degree-twelve scalars can
extend. The full invariant leading space has dimension at most
**11**, contradicting (1). This rules out the isolated 302016
as a free discarded image, not every second-order mixture. Use
Rust edition 2021 with optimization and overflow checks; the
character reader consumes one_flip.log and pencil_exact.log.
