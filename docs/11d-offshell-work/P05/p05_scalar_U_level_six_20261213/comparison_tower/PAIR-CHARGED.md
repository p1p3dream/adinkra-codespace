# Actual two-form image on the punctured null cone

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Conditional test of an infinite-pole lattice

Use precisely [PAIR-PRICE](PAIR-PRICE.md) A, including K=0,
algebraic locally finite Spin action on the global module, and
the two specified generic factors over rational T. In particular
Z has scale r=p², not a higher power. Let P be its P_n or the
union projection through N. Let H be the projection to spinorial
G types in V within sup distance 15 of the indicated weight
region, in ordinary coordinates (take the union for several n).
These are whole isotypics in an equivariant lift frame. Use
unscaled Z, **not** Z/r.

At every geometric punctured null point e, use a null frame
with screen E9 and write Z(e)=e wedge a + C, with screen vector
a and screen bivector C. For every scalar linear combination D
of these 45 entries with **nonzero coefficient vector on a**,

    rank (H D H) = Theta(n^18), or Theta(N^19) for the union.

In particular a positive fraction of the band cannot be in
the common kernel of all charges Z. The constants are uniform
in the direction and combination. This is not a claim about
i_e Z (zero), about pure C combinations, or about a wave
subspace. H need not be invariant under the supercharges.
The conclusion excludes thin charged tails in these ranges;
it neither produces nor excludes a lattice with dense charged
auxiliaries and an uncharged 256-wave and first normal.

## B1. The frame is valid at punctured null points

Do not evaluate an arbitrary element of T_m at a nonzero
point. Use the global equivariant map T tensor V -> L induced
by the chosen lifts from [PAIR-TRAIT](PAIR-TRAIT.md) B1.
It is injective by generic independence and an isomorphism
after localizing at m. Its cokernel is a union of coherent
equivariant submodules: take the T-span of any finite Spin
span. Each has closed invariant support avoiding zero, hence
avoiding the punctured null orbit, whose closure contains zero.
This argument also works after extending constants. Localization
of the map at any such point is therefore an isomorphism.
In these frames whole-type projections commute with the null
little group, and every compressed matrix has regular entries
there. In particular generic ranks on the cone equal ranks on
its nonzero orbit by covariance for the joint family.

## B2. A bounded window of unscaled jets

Use E from PAIR-PRICE B1, the coefficient output of q_j mod r^4,
4 <= j <= 9. Write N_H for the joint coefficient output of

    H Z_j H mod r,   1 <= j <= 6,

over the 55 components of the two-form. Subscripts denote
homogeneous Taylor degrees at zero. We have

    dim P E <= (1+B+B²+B³) dim N_H,           B=75075.           (1)

Indeed the degree j coefficient family of Z shifts each G
highest coordinate by at most j+1. Its tensor labels are from
Sym^j U times exterior-square U for the eleven-vector U.
Each coordinate of a weight is bounded by j+1 (a bivector
cannot repeat a vector weight of one sign). In the alternating
Weyl numerator add this weight after shifting by rho, then
sort absolute values and subtract rho. Taking absolute values
and sorting are nonexpanding in the sup norm, giving the
claimed necessary bound; singular terms drop. Spinorial parity
is preserved.

For any fixed component p_i, p_i q is proportional to a sum
of products of five Z entries. At degrees 5 to 10 each factor
has degree 1 to 6 since Z_0=0. Tracing back from P through
such a product, every partial path, **including the input**,
is within distance sum(j+1) <= 15. Thus all five operators
can be replaced by their H compressions for these coefficients.
No statement about the bandwidth of the full rational operator
is needed.

Choose a linear section of homogeneous polynomials modulo r
in each degree. Write each compressed jet as its lifted class
plus r times a polynomial matrix. Expand the product modulo
r^4. There can be at most three r factors. At the first lifted
class from the left its coefficient output lies in N_H. To
its left act at most three coefficient matrices from the
r-quotients, whose degrees are 0 through 4. There are at most
55 times binom(15,11)=75075 such matrices, counting monomials
in the eleven momentum variables. Sum the resulting word-image
dimensions and finally apply P. Taking coefficients or reducing
scalar polynomials cannot enlarge that output span. Multiplication
by p_i is injective modulo r^4 since the quadric is prime and
does not divide p_i. It therefore preserves the coefficient
span (extend any functional from the image). This proves (1).

## B3. Null rank rather than coefficient count

Let s be the rank of the horizontal concatenation of all 55
compressed operators at generic null momentum. Then

    dim N_H <= 60333 s.                                         (2)

Evaluate on t u for a generic null u with independent parameter
t. Over the Laurent field the same rank s holds. Saturate this
column span in the power series lattice in t. Its rank is s,
and every original column divided by t belongs to it. Hence
at a fixed u the coefficient of t^j before division has output
dimension at most j s (expand a lattice basis through order
j-1). For each j take independent generic null evaluations in
a common field until they span the dual of degree j polynomials
modulo r. This works because a polynomial vanishing on the
cone is divisible by r. As in PAIR-PRICE B4 this finite step
is necessary: one generic rank is not the coefficient span.
Summing j times [binom(10+j,10)-binom(8+j,10)] gives (2).

## B4. Individual longitudinal entries

By transversality only 45 entries are needed. Consider the
orbit of the chosen coefficient functional in the dual of
E9 plus exterior-square E9. Its projected vector span is all
nine by screen rotations, including when the initial vector
is isotropic. Under null translations with parameter v the
screen bivector stays fixed and a changes by contraction of
C with v, up to sign. Taking differences of translates
therefore spans all pure bivector functionals: the wedges
of v with the rotated vector span exterior-square E9.
Consequently one can choose 45 orbit elements forming a
basis. Their compressed matrices are conjugate, so

    s <= 45 rank(H D H).

This orbit-span argument avoids any choice of real metric.
Combining (1), (2) and PAIR-PRICE B3 gives the explicit lower
bound dim(P E) / [45 x 60333 x (1+B+B²+B³)] for each rank.
For the union first sum the disjoint coefficient contributions
as in PAIR-PRICE B5, not the matrix ranks. The ambient upper
bound there still holds: enlarging the band by a fixed distance
leaves a,b=n+O(1) and c,d,h bounded, and changes only the finite
list of shapes. This proves A.

## C. Controls

The saved [handoff](paircharge-handoff.py) checks all ordered
five-degree decompositions, the two coefficient budgets, and a
45-row null-shear spanning control. The general isotropic case
uses B4, not this finite check. The hand review of the transfer
is Sol turn 01a27620-505b-7a90-b681-f4a261ed8c75. Its unit-vector
estimate used 81; the orbit-basis proof above uses 45 uniformly.
No field matrix, physical input or prior search is run here.
