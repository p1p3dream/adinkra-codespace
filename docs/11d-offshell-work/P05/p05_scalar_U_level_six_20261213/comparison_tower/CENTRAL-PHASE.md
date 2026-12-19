# A central phase obstruction inside the torus window

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract

Use exactly [DIRAC-WALL](DIRAC-WALL.md) A, including the strong
generic invariant-subspace test **over rational T**, not merely
exclusion of smaller cardinal rank. At a geometric generic spectral
point suppose the stabilizer H in D = Spin(10) contains g, a lift
of minus the ten-dimensional identity. This is automatic for a full
maximal torus and more generally whenever the transverse five-form
vanishes: the two-form is transverse by DIRAC-WALL and the remaining
five-form is p wedge a four-form. Conversely g negates a transverse
five-form. This hypothesis is stronger than no zero weight for a
smaller torus. No wave or kinetic hypothesis is used.

Then **one geometric simple factor is impossible**. For bracket rank
2d and multiplicity twist g-phase i^k as defined below, every factor
must satisfy

    d + 2k = 2 mod 4.

In particular the rank is divisible by four. At full bracket rank 32
the twist must be spinorial, and the two opposite trace phases must
both occur. This rules out the geometrically simple analogue of the
incidence construction, even without finite generation at the vertex.
It does not exclude a rationally simple descent exchanging factors.

## B1. A normalized trace that must vanish

Use compact characters as in DIRAC-WALL B1-B2. The geometric generic
little-group space X is a finite sum of sections on D/H with finite
fibres E; X = Res V - C in multiplicities, V the vertex, C finite.
At least one orbit has positive dimension. Use the positive quadratic
D-Casimir A with eigenvalue (b,b+2 rho_D) in ordinary orthogonal
coordinates. Write h(t)=Tr_X exp(-t A). We claim

    lim_{t down to 0} Tr_X(g exp(-t A))/h(t) = 0.                (1)

On the compact homogeneous bundle the Casimir is of Laplace type
for the normal homogeneous metric: its principal symbol sums squares
of the infinitesimal action vectors, the orthogonal quotient metric.
Peter-Weyl gives the same finite multiplicities on smooth sections
as for the algebraic induction. Since g is central and lies in H,
it acts over the identity by the fibre endomorphism E(g). For an
orbit of dimension n the two leading heat coefficients are

    vol(D/H) (4 pi t)^(-n/2) times dim E and tr E(g),

respectively, with errors little-oh of t^(-n/2). See
[Vassilevich, Heat kernel expansion, (4.26)](https://arxiv.org/pdf/hep-th/0306138#page=40);
equivalently split the bundle by the four phases before taking the
ordinary trace. Thus h diverges, h(t/2)/h(t) is bounded and C is
negligible. This doubling bound matters for the next step.

Use the restriction side to prove (1). For each B5 highest weight a
the D5 labels b form an interlacing box of mesh 1:

    a_i >= b_i >= a_(i+1) (1<=i<=4),    -a_5 <= b_5 <= a_5.

The g-phase is exp(i pi sum b_i), up to choosing the inverse lift,
so alternates in each coordinate. Truncate to b_1 <= R/sqrt(t).
In each nonempty remaining box one interval has length at least
(min(a_1,R/sqrt(t))-1)/5 by adding the lengths. Along a longest
interval of length L with the other coordinates fixed, dim D_b
is a positive polynomial of degree at most eight (product of
positive affine Weyl factors, including constants). Multiplying
by the Gaussian exp(-t A_b) preserves log concavity. Its alternating
sum is bounded by twice its maximum. For large L this is O_R(1/L)
times the unsigned sum: rescale the interval to [0,1], where a
degree-eight polynomial has derivative bounded by a fixed multiple
of its supremum by finite dimensionality. A fixed positive fraction
of the samples is at least half the polynomial maximum, and the
Gaussian is between a positive R-dependent constant and 1 for
0<t<=1. This estimate is uniform even next to chamber walls.

First discard the bounded a_1 labels, of finite total dimension by
admissibility. For fixed R make the remaining relative bound as small
as desired by increasing that cutoff and then taking t small. Outside
the truncation the relative bound is at most exp(-R^2/2) times
(h(t/2)+O(1))/h(t), since A_b >= b_1^2. Now take R large. This
proves (1) without assuming a growth bound on the vertex multiplicities.

## B2. The fibre calculation and rational descent

Work on the generic norm shell over Q(r) as in DIRAC-WALL B1.
A geometric simple subobject exists: on any one of its finitely
many closed orbits take a minimal joint subspace of the finite fibre
under stabilizer and letters and transport it. It is coherent and
defined over a finite extension (use finitely many generators and
relations over the spectral coordinate ring). Sum its Galois
translates. The sum descends and exhausts the shell by rational
simplicity. A sum of simple subobjects is a direct sum of a selection
of them. Thus all geometric factors are conjugate, with equal bracket
rank and orbit dimension. This works also with parity imposed:
one can use graded simple subobjects throughout.

In the fibre the radical letters generate a nilpotent invariant
ideal and hence act trivially. The 32 labels restrict to the two
half-spinors. The order-four g acts by i and -i; invariance of
the bracket pairs these spaces and vanishes internally on each.
On the nondegenerate quotient the two spaces are dual polarizations
of dimension d. Since g is central in H, they are H-stable even
for disconnected H. On the exterior simple of the i-space use the
honest exterior H-action. Removing this matrix algebra leaves a
simple H-module U (in one parity), so g acts there by i^k. Thus

    dim E = 2^d dim U,     v = tr E(g) = (1+i)^d i^k dim U != 0.

At d=16 the term "spinorial twist" refers to U in this exterior
normalization: g^2 = -1 acts by -1 when k is odd.

Galois transport with a change of frame acts on the order-four
centre by identity or inversion and on fourth roots of unity by
identity or conjugation. Therefore the fibre traces are v or its
complex conjugate. In the heat quotient the limiting average uses
positive weights proportional to volume times fibre dimension, all
with the **same real part** of v/dim E. Equation (1) requires this
real part to be zero, which gives the congruence in A. Both signs
must then have equal total weight. At full rank a single geometric
orbit with one simple fibre of dimension 65536 fails; at least two
simple contributions of that size are needed across the geometric
decomposition. These dimensions are not momentum ranks.

## B3. Why this stops short of the rational decision

For a maximal torus one can see the cancellation on actual weights.
Use the exterior character F of a half-spin polarization at full
rank. It is unchanged by flipping the polarization: dualizing
the weights in the product of (1+x^w) costs the determinant,
which is trivial. Twist by the two weights (1,1,1,1,+/-1)/2.
Their g-phases are opposite imaginary numbers. The D5 Weyl average
of the pair of twisted characters is F S/16, S the restricted
32-spinor. This is a character-level test, not a descent or lattice.

Even the symmetric one-row Dirac tests can miss this case. Let
Delta be the half-spin difference and write F=F_int+F_half by weight
parity. F_half/S is an integral-weight Laurent polynomial: invariance
under individual inversions pairs each odd exponent in x_i^(1/2)
with its negative and gives a factor x_i^(1/2)+x_i^(-1/2).
For integral B5 labels the constant term against |Delta|^2 F S/16
therefore uses |Delta S|^2 F_half/(16 S). For half-integral labels
mu+(1/2)^5 use the Weyl determinant identity chi_B = S chi_C(mu);
the resulting multiplier on chi_C is |Delta S|^2 F_int/16.
Here |Delta S|^2 is the product of 2-x_i^2-x_i^(-2).
For one-row mu or integral one-row labels the symmetric-power
series have denominator product (1-t x_i)(1-t/x_i), numerator
1 for C or 1+t for B. In one coordinate the constant term of

    x^j (2-x^2-x^(-2))/((1-t x)(1-t/x))

is 2 for j=0, t for |j|=1 and -t^(|j|-2)(1-t^2) otherwise.
Both series terminate. This tests neither multirow positivity nor
equality of the unmultiplied restriction characters.

## C. Checks

Sol hand checks: 01a275b2-f1f9-7510-a3ad-69d54885208a (heat estimate,
descent and phases), 01a275af-13ba-7d11-b207-69b28aef4011 (paired
character and one-row cancellation). [Integer control](ten_toruswall.rs)
enumerates all exterior monomials for d=0 through 16, all four twists
and compares the g trace on 65 one-row restrictions with the coefficient
of (1+t)^(-9). [Log](ten_toruswall.log). The heat argument, not the
finite sample, proves (1).
