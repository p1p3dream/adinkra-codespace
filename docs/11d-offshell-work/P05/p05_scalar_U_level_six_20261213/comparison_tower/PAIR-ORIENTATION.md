# Infinite orientation poles are necessary on the exchanged pair

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Exact obstruction

Take the two geometric factors in [PAIRED-ORBIT](PAIRED-ORBIT.md)
with their indicated twists, one of each. Use direct visibility
K=0 and the strong algebraic hypotheses of DIRAC-WALL. Let
R=T_(r), r=p², and use the local free lattice of [PAIR-TRAIT](PAIR-TRAIT.md).
Fix the sign of orientation. Up to a nonzero constant write

    star(Z wedge Z wedge Z wedge Z wedge Z / 5!) = p q,
    A = q/r^4,                  A² = r.

Absorb the fixed metric and product of five eigenvalues into
the normalization of q, extending constants if needed. Indeed
Z=r B and the squared length of the Pfaffian vector is a nonzero
constant times r^10. The sign distinguishes the two geometric
orbits at a generic momentum. All this is before imposing any
wave. Entrywise q is regular at m: each p_i q is integral and
the different p_i have no common prime factor in T_m. The
matrices on the local lift basis have finite columns by the
local basis lemma. Only r can be a pole of A.

Then the pole module

    (A L_R + L_R) / L_R

cannot have finite length. It is killed by r^4, so some layer
must have infinite dimension over the residue field. In
particular the normalization cannot be added integrally, even
though the unnormalized tensor operators are regular. This
does not prohibit an infinite polar part and does not assume
that strict closure gives the normalized operator on the lattice.

## B1. Why the signed difference is a different test

Use G=Spin(11), D=Spin(10) and S the 32. On a generic ray
p=t e, e²=1, the trace of A/t on each D multiplicity space
is the signed multiplicity in X+ minus X-, the two induced
characters, up to a common sign. Use conjugate frames consistent
with e and with this orientation. Both eigenspaces are fixed
by the little group; the generic identity suffices.

Suppose first that A preserves the local lattice. Expand
A=A0+A1(p)+... at the vertex on lifts of V. The constant
coefficient squares to zero. The linear coefficients anticommute
with it. On W=ker A0 / im A0 they therefore induce an ordinary
eleven-vector Clifford action: the degree-two terms with A0
are zero on cohomology. For each D type, the trace of A/t
is constant since its square is one; the coefficient of degree
zero is the trace of A1(e), equal to that on W. Indeed A0 maps
the quotient by its kernel to its image and intertwines the
linear jet with its negative there. All multiplicity spaces
in this trace are finite by DIRAC-WALL B2.

Over split constants the two volume signs give

    W = S tensor Y+  plus  S tensor Y-,
    X+ - X- = Delta Res(Y+ - Y-),

where the sign of Delta is fixed by the first volume sign.
This uses the matrix Clifford action, not a supposition of
trivial Spin action on multiplicities. Explicitly take Hom
from each of the two simple Clifford modules with the Spin
action by conjugation. The Clifford unit vector e acts on S
with the two half-spin eigenspaces in opposite order for the
two signs. Each Y has admissible restriction since W does and
S is finite: a repeated D type would produce a repeated type
after tensoring.

In the Weyl-average convention of [PAIR-BOXES](PAIR-BOXES.md),
the **difference** has multiplier F Delta/16 up to global sign:
the two twists average over the two respective 16-element
Weyl orbits and F is unchanged by reversing polarization.
For integral G tests the resulting signed coefficients are

    d_a = <Delta Res chi_a, X+ - X-> / 2
        = CT [ F0 |Delta|² Res chi_a ] / 32

in a consistent sign convention. F0 denotes the integral-weight
part of the 16-letter exterior character. Absolute values are
independent of sign conventions. Orthogonality of the two
endpoints identifies d_a with the multiplicity difference in
Y+ minus Y-. In particular d_0=4 and d_vector=-31 would cost
at least 35 copies of S in W: S occurs in S tensor 1 and S
tensor the eleven-vector by the gamma map. But V has only 32
by the unsigned transform CT F0 |S Delta|² / 32. This already
rules out a regular A.

## B2. Why a finite polar correction cannot suffice

If the pole module has finite length, take finitely many
generators. Their supports modulo the lattice on the lift
basis are finite. Enclose these indices in a finite sum of
whole G isotypics and project to that sum by P; multiplicities
are finite by admissible restriction. Thus B=(1-P)A has integral
entries over R. The only possible pole was r, so B is regular
at m. Moreover B²-r has image inside finitely many G types:
the difference is made of terms with P or A P on the left,
and A on a finite basis set has finite column support. The
same image bound holds for all Taylor coefficients.

Here are the details for passing to a Clifford action with this
finite error. Remove those exceptional G isotypics to form the
cohomology H of B0 on their complement. B0 preserves types.
Each linear jet changes G type only within the finite tensor
product with the vector, and the same bounded-neighbor assertion
holds for the quadratic jet with its two indices. Choose equivariant
cycle representatives and projections to H, taking zero on the
removed types. Sandwich the linear jet between them. Outside
the removed types and their first two vector neighbors the
linear terms descend, and their squares on cohomology equal
the metric by the calculation of B1. Indeed intermediate
differences of representatives are boundaries, still boundaries
after one more linear step. Thus the defects in all Clifford
relations on H have image in a finite-dimensional G space.
Take the sum of their images, and apply all words of lengths
zero through eleven to it. This enlarged space is finite and
G-stable. It is invariant under the jets: straighten a word of
length twelve by the Clifford relations; each error lands in
the original defect space followed by at most ten letters,
and every ordered twelve-letter word has a repetition. On the
quotient one has honest Clifford relations.

On each D type outside a fixed finite list B(te) agrees with
A(te), since PA has target in the restriction of the deleted
space. Exclude also the D types of the finitely many exceptional
neighbors and of the enlarged defect space. Then the trace
argument on B0 cohomology is unchanged. Consequently the signed
difference equals Delta Res(Y+ - Y-) up to a **finite** D
character. The quotiented cohomology still has admissible
restriction. Thus d_(n,0,0,0,0) must be eventually zero: the
finite error misses large endpoints, and every one-row harmonic
contains the trivial D type on restriction.

## B3. Nonterminating signed tail

As in TWIST117 B2 the one-axis numerator, over 1+t, for absolute
integer exponent k is 2 at k=0 and -t^(k-1)(1-t) otherwise.
The harmonic numerator contributes another 1+t. At -1 a
single numerator is 2(-1)^k. Hence the numerator of the
signed generating function over (1+t)^4 is, at -1,

    (2^5 / 32) F0(-1,-1,-1,-1,-1) = 256.

Indeed on a lift each even-minus spin weight has phase i,
so the even subsets give the real part of (1+i)^16. This
contradicts termination. Notice why the two-factor positive
box calculation does not detect this obstruction: there the
sum has S in place of Delta.

## C. Exact checks

[Reader](ten_pairorient.rs), [output](ten_pairorient.log).
All 32,768 even subsets give 2,873 weights. In ascending degree
the numerator is 4,-15,45,-35,115,23,75,10. The linear
coefficient of the series is -15-4(4)=-31. The independent
five-coordinate finite difference for the unsigned spinor
multiplicity gives 32. Sol hand check
01a27614-db31-7931-91d5-1d5bfa9ba27c confirmed the regular
case, including the endpoint factor and both small coefficients.
The fourth-order pole, not a finite prefix, is the obstruction
to the finite-error version.

Sol hand check 01a27616-4da7-7940-97a4-0192897f82a5 confirmed
the finite polar correction, Clifford repair and signed pole.

## D. A bounded-coordinate version

There is a further localization of B2. Even the projection of
the polar image to the G output types with **fourth ordinary
coordinate at most 14** must have infinite length. This concerns
the constant lift basis of B1, not a little-group action on the
DVR. Suppose this projection had finite length. Take P to delete
its finitely many supporting isotypics as before and **all**
types with fourth coordinate greater than 14. The column-finite
B is regular and

    B²-r I = -r P - B P A.

The new infinite part of the defect has output third coordinate
greater than 14. Indeed any input and output connected by B
share a D constituent on a generic ray, by equivariance and
density of its rotations; interlacing gives output third at
least input fourth. The old finite support also has only
finitely many possible outputs by admissibility.

Run B2 deleting those exceptional G types. The defects of the
linear jets on cohomology now have image in finitely many types
plus types with third coordinate greater than 12: at most two
vector steps were used, each changing any coordinate by at
most one by the vector tensor rule. Straightening with eleven
further steps gives an invariant defect space contained in a
finite set of types plus types with third coordinate greater
than 1. It need not be finite-dimensional; quotienting still
gives a genuine Clifford module with admissible restriction.
Neither the extra removed space nor these extra defect types
can contribute to the D endpoints (n+1/2,1/2,1/2,1/2,+/-1/2)
because the second D coordinate dominates the third G coordinate.
Likewise PA misses these endpoints outside a finite set. Thus
the same signed trace computation applies at the endpoints for
all large n, again impossible. This refinement is additional
to the hand check. It does not assert a bound on the first
three coordinates.
