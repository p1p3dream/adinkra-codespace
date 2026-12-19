# A positive fraction of the bounded two-row band must carry poles

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract and result

Take exactly the exchanged pair of [PAIR-ORIENTATION](PAIR-ORIENTATION.md)
A, under direct visibility K=0, strong generic test over rational T
and algebraic Spin covariance. Work over split constants for the
characters. The field lattice has the equivariant lift basis of
[PAIR-TRAIT](PAIR-TRAIT.md) B1. In **any** such basis use V for
the vertex, G=Spin(11), D=Spin(10), R=T_(r), r=p², and q=r^4 A,
A²=r. Define the output projection P_n by the following whole G
isotypics of spinorial highest weight (a,b,c,d,h), ordinary units:

    a >= n-5/2,   b <= n+7/2,   a-b <= 16,   c <= 7/2.

With L already after gauge, write

    k_n = length_R ((P_n A L_R + P_n L_R) / P_n L_R).

Then **k_n = Theta(n^18)**. The four-layer ambient length
4 dim(P_n V) has this same order. Thus vanishing polar density
in these bands, even along a subsequence, is impossible. The
projection to their union for 8 <= n <= N has length Theta(N^19).
These are lengths of projected images, not dimensions of a
chosen finite column set or counts of charged eigenstates.
This strengthens infinite length but does not exclude a lattice
paying the price. No wave or equation assumption is used.

## B1. Six homogeneous pieces force a local defect estimate

Since i_p Z=0, Z vanishes on the vertex by TRANSVERSE-TOWER B1.
Thus p q, proportional to the dual of the fifth exterior product
of Z, starts in degree five. The regular q starts in degree four.
Write q_j for its homogeneous terms. Let E be the span in V of
all coefficient images of the classes

    q_j mod r^4,   4 <= j <= 9.

This means apply all linear functionals on the degree-j part of
T/(r^4) and take the joint span of the images. E is G-stable.
Split off the radial pieces r^4 B0 and r^4 B1(p) in degrees
eight and nine by G-equivariant splittings of homogeneous scalar
polynomials. Here B0 is G-linear, B1 a vector operator.

On p=t e for a unit e write A(te)=sum_(i>=-4) t^i M_i.
Use multiplicity ranks on one D type tau, with b_tau=mult_tau E,
denoted b' in this paragraph. All M_i for negative i, M_0-B0
and M_1-B1(e) have output in E. All computations are finite
on this multiplicity space by admissibility. From A(te)^2=t²,
rank B0² <= 6b': at degree zero the negative-left terms and
left correction have image in E, the four negative-right terms
in the M_i E for i=1..4, and the remaining correction in B0 E.
Project im B0 equivariantly onto im B0 intersect ker B0 along
a complement. The resulting d0 squares to zero, with correction
rank rank B0² by the first isomorphism theorem. Put B=B1(e).
Then

    rank {d0,B} <= 21b',
    rank (B²-I+{d0,M_2}) <= 21b'.

Indeed in degree one or two all negative-left products and
the two left replacements together cost at most 7b', using
E plus im(B0-d0). Four negative-right products cost 4b'.
The two right replacements cost at most 7b'+b', respectively,
even after left replacement. The displayed bounds round up.

Split the d0 complex equivariantly and let P project onto its
cohomology representatives H. Write I-P=d0 s+s d0, using
the inverse of d0 between the two contractible pieces. On H
take J(p)=P B1(p) P and C(p)=J(p)^2-r I. Thus

    rank C(e) on tau <= 63 b_tau.

Indeed P(B²-I)P costs at most 21b' since the anticommutator
with d0 drops out. In P B (I-P) B P each of the two terms
factors through {d0,B}, costing at most 21b' apiece.

## B2. Repair and signed ranks, with bounded D propagation

Write U for the eleven-vector, T10 for the ten-vector. The image
of all polarized Clifford defects is a quotient of D spaces
contained in the following multiplicity bound:

    (1 + T10 + Sym² T10) tensor im C(e).

To see it, choose rotations L_v with L_v e=v perpendicular to e,
linear in v and D-equivariant. The first commutator with C(e)
gives its tangent derivative. Symmetrized double commutators give
all second tangent derivatives up to a radial first derivative
(the symmetrized L_v L_w e is a multiple of e). Homogeneity
recovers all quadratic coefficients. The images therefore lie
in the span of im C(e), its single rotations and symmetrized
double rotations; right actions in a commutator use the same
input space. This proves the bound without rotating a single
D type through an uncontrolled number of types.

Enlarge this G-stable defect space by J words through length
eleven, as in PAIR-ORIENTATION B2. Modulo shorter words,
alternating the labels suffices: a symmetric interchange gives
a scalar term and an error landing in the defect space with
only shorter words still to apply. Length twelve gives nothing
new. Quotient by the enlarged space, of D multiplicities l_tau.
The quotient W is an honest Clifford module. Coefficientwise,

    l_tau <= 63 mult_tau (K tensor Res E),
    K = Res(exterior* U) tensor (1 + T10 + Sym² T10).

We need a **rank** estimate, not a bound on traces of unbounded
jet entries. On tau the rank over the Laurent field of A(te)
plus or minus t I is at least

    rank d0 + rank (J(e) +/- I on H) - 7 b_tau.

Remove negative powers and replace M_0,M_1 by d0,B. All errors
in this one operation land in E plus im(B0-d0), costing at most
7b_tau. Pivot on a constant invertible block for d0. The induced
first-order block from ker d0 to coker d0 contains the indicated
cohomology compression: both off-pivot blocks vanish at order
zero, so the Schur correction starts at order two. Passing to W
can only decrease the compressed ranks. On W the two ranks sum
to dim W on this multiplicity space. For A they sum to dim V
there, which is 2 rank d0 + dim W + l_tau. Applying both lower
bounds gives

    |signed A multiplicity - signed W multiplicity|_tau
        <= l_tau + 14 b_tau.                                      (1)

## B3. Exact endpoint price

Write H_n for the G harmonic, S for the 32. By PAIR-ORIENTATION
the signed A character has opposite coefficients at the two
endpoints tau=(n+1/2,1/2,1/2,1/2,+/-1/2) (the two induced
characters are exchanged by the diagram flip). For n>=8 each
has absolute value

    D_n = (256 n^3 - 1269 n^2 + 3551 n - 3414)/6.

This follows by expanding the saved numerator over (1+t)^4.
For W the signed character is Delta Res(Y+ - Y-); its endpoint
coefficients vanish for n>=8. Indeed a copy of H_n in either Y
would force the Cartan type (n+1/2,1/2,1/2,1/2,1/2) in W and
hence V. By [PAIR-BOXES](PAIR-BOXES.md) B1 its multiplicity in
V pairs F0 with the C5 symmetric power of degree n. On the five
block SU(2)s that power has highest tuples of sum n, by expansion
on the direct sum of doublets. The largest tuple sum in F0 is 7.

For either endpoint, K tensor tau has 127 distinct types sigma
with total multiplicity 4272. Their first coordinates differ
from n+1/2 by at most three, and their second coordinates are
at most 7/2. See C for the uniform check. By (1), self-duality
of K, and inclusion of tau itself, at least one such sigma has

    b_sigma >= ceil(D_n / (14 + 63 x 4272)) = ceil(D_n / 269150).

Interlacing forces every G contributor to this b_sigma to
satisfy the a,b,c bounds of A. Moreover the C5 label obtained
by subtracting (1/2)^5 must pair with F0. That C5 representation
occurs in the product of symmetric powers with its row lengths:
the ordinary partition component in that product on the defining
ten-space contains its symplectic highest vector (use flag wedges
on an isotropic five-plane, or row symmetrization of their product).
On the five blocks, the first row contributes highest sum a-1/2;
the other rows can lower it by at most the sum of their lengths,
by the SU(2) tensor rule. Thus a-b <= 7 + (c+d+h-3/2) <= 16.
All these G contributors belong to P_n. Each contributes at most
one copy of sigma by multiplicity-free branching.

For n>=23 each such G type has dimension at least

    (2(n-22))^15 / 14982473318400.

Indeed b>=n-18.5 and c<=3.5. The fifteen Weyl factors for the
first two short roots, their sum, and their twelve links to
the last three all have numerators >= n-22. The denominator
shown uses doubled rho. Every other factor is at least one.
Hence dim P_n E is at least this quantity times ceil(D_n/269150).

## B4. From coefficient images to actual pole length

Let P* be any finite output projection to whole G types. Put
k=length_R im(P* q mod r^4). This equals the corresponding polar
length by multiplication by r^4. We claim

    dim P* E <= 1005504 k.                                       (2)

Extend the generic null DVR by evaluating p=t(u+epsilon f),
where u is a generic null vector, f is dual null with u.f=1,
and t is independent. Use the DVR of epsilon power series with
coefficients in the Laurent field in t over the enlarged constants.
The residue map at epsilon=0 is injective on the generic cone
field since t u is generic; r maps to 2 t² epsilon. Thus units
stay units and the extension is flat (torsion-free over a DVR)
with ramification one. Modulo epsilon^4 the projected columns
span, allowing epsilon multiples, a Laurent-field space of
dimension k, counting all four slots. This follows also by
extending a composition series.

Saturate this span inside the power series lattice in t, giving
a free lattice of rank k by the DVR submodule theorem. All
original columns have order at least four in t, since the
denominators are regular at the vertex. After division by t^4
they belong to the saturated lattice. Their coefficient at
degree j before division therefore spans at most (j-3)k
dimensions, by expanding in a power series basis through
degree j-4. This holds also after selecting any one epsilon
slot. The coefficient is exactly the degree-j homogeneous
piece evaluated at u+epsilon f.

One generic matrix rank does not bound the span of all its
coefficient images. For each j use a basis of evaluations of
these slots on the degree-j part of T/(r^4). They separate:
a polynomial whose evaluations vanish modulo epsilon^4 at
generic u,f has order at least four at the generic prime r,
so is divisible by r^4. Equivalently take independent generic
points in a common extension and read the slots; if their
evaluations do not yet span the dual, a nonzero polynomial
in the common kernel is separated by a fresh generic point.
The rank bound holds at each point by base extension. Thus we
can sum over a basis of size binom(10+j,10)-binom(10+j-8,10),
using zero below the lower index. Across j=4..9 these sizes sum
to 167584. Multiplying by six proves (2).

## B5. Matching order, not an exclusion

There are boundedly many shapes in this band since both a and b
are n+O(1) with a-b bounded, and the other coordinates are bounded.
Each has dimension O(n^15) by the same Weyl factors. Each occurs
in V with multiplicity O(n³): it supplies the D label
(a,c,d,h,h) by interlacing. This D label occurs as the Cartan
component of the traceless symmetric power of degree a-c times
a fixed type (c,c,d,h,h) from a finite list. At degree m the
weight w of the traceless symmetric power has multiplicity

    binom((m-sum |w_i|)/2 + 3, 3)

for nonnegative integral half-difference, and zero otherwise.
Count the five opposite pairs in Sym^m T10, then subtract the
trace at m-2. Thus every weight of that tensor product costs
O(n³) copies. Torus reciprocity with the fixed finite fibre
of the pair gives the same upper bound in X=Res V.

Consequently k_n <= 4 dim P_n V = O(n^18), while B3 and (2)
give Omega(n^18). For the union take every 23rd n between N/2
and N: their a ranges are disjoint. Sum the lower bounds on
**coefficient-space dimensions** first, then use (2) on the
union projection once. Polar lengths on overlapping or even
disjoint target projections need not be additive. The upper
bound follows by summing ambient dimensions. No claim is made
about polar density in all other G sectors.

## C. Exact checks and handoff

[Reader](ten_pairprice.rs), [log](ten_pairprice.log). The
[one-shot handoff](pairprice-handoff.sh) consumes the signed
numerator and unsigned tuple receipts, never the underlying
searches. It checks input hashes before and after, reserves
one transition and declines to repeat a sealed execution.

For K tensor tau the reader expands the signed ten weights,
the trivial slot in U, and the 66-dimensional derivative factor.
It multiplies the alternating D5 numerator by this weight sum:
shift by rho, add a weight, kill repeated absolute entries,
sort and correct signs by even sign changes, subtract rho.
This is the Weyl character identity, not an extrapolation.
Already at n=8 the leading shifted coordinate stays strictly
largest for every shift, so all subsequent decompositions are
its translates. The two signs agree on the counts. At n=128
the largest required b_sigma is at least 320; at 1024 it is
at least 169392. Neither a fixed pole budget nor concentration
at arbitrarily large third coordinate suffices.

Sol hand checks 01a2761c-508e-7390-b5f8-5ac1ad0c5ffc and
01a2761d-aab9-7d73-814b-3510a94480d5 address B1-B2 and the
projection bridge respectively. They do not replace the integer
reader or constitute an existence proof.

Sol turn 01a2761e-d02e-78e2-8d81-eaf51792a407 checked B5 and
the union argument. See [PAIR-CHARGED](PAIR-CHARGED.md) for
the passage from this price to unnormalized null-fibre ranks.
