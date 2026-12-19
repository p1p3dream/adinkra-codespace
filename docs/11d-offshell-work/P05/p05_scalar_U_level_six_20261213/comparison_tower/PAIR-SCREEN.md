# The charge cannot concentrate in the null longitudinal directions

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. New obstruction, not an existence decision

Use exactly [PAIR-CHARGED](PAIR-CHARGED.md) A. In particular this
is the specific pair, direct K=0, strong test over rational T,
ordinary weights, and the same two-sided compression H in an
equivariant lift frame. At every geometric punctured null point e,
write Z=e wedge a + C. The previous conclusion holds even for
**every nonzero pure screen combination** of the 36 entries of C:

    rank(H D H) = Theta(n^18), or Theta(N^19) for the union.

Together the two statements cover every nonzero functional on
the 45 allowed coefficients. They do not apply to functionals
identically zero by transversality. In particular no visible
extension of this pair with a longitudinal-only null action,
or even with subdensity screen action in a subsequence of these
bands, can work. Neither the rank on the wave nor the existence
of a dense extension is determined.

## B1. Force a screen factor before the first jet bound

Use metric identification, and fix a constant nonzero covector l.
Set x=l(p). The polynomial identity

    x Z = L + F,     L = p wedge i_l Z,     F = i_l(p wedge Z)

has two advantages. F belongs to exterior-square ker(l), so
has at most 45 coordinates in a **constant** basis. Also
L wedge L=0. The uncompressed two-form entries commute, so
as operator-valued exterior forms

    x^5 Z^5 = F^5 + 5 F^4 wedge L.                              (1)

Here powers are exterior products. This use of commutation
precedes all projections. No identity of this kind is assumed
for the compressed operators.

For p=e null, F is x C minus e wedge i_l C. The longitudinal
part drops out entirely. When x is nonzero, projection to
the screen recovers x C, so the joint image of the F entries
equals that of the C entries, including after compression.
Although a fixed l need not work at every e, it works at the
generic point. The screen rank statements are intrinsic and
transport by covariance, not by specializing a chosen inverse
of x.

## B2. Bounded propagation, including the input side

Let E,P be as in [PAIR-PRICE](PAIR-PRICE.md), and let N_F
be the joint coefficient output of H F_k H modulo r, for
homogeneous degrees 2 <= k <= 7. Then

    dim P E <= (1+b+b²+b³) dim N_F,       b=196560.             (2)

To see this, use one fixed nonzero coordinate function p_i in
the Pfaffian identity. Up to a unit constant, x^5 p_i q is a
component of the dual of (1). Multiplication by x^5 p_i is
injective modulo r^4, since r is prime and divides neither
linear form. Thus the degrees 4..9 for q can be read without
loss in degrees 10..15 of (1). Every factor has degree at least
two, so none exceeds seven. Each degree k factor uses just Z
of degree k-1 times a scalar variable and constant index maps.
This shifts a G highest coordinate by at most k, **not** k+1,
by PAIR-CHARGED B2. Hence all paths reaching P already stay
within H: insert H on both sides of every factor in the two
ordered products on the right of (1) for this coefficient test.

Split each compressed F_k into a lift of its class modulo r
and r times a polynomial matrix of degree k-2. There are at
least four F factors to the left of any L. Modulo r^4, every
surviving product therefore has a lifted F factor; choose the
first from the left. Its coefficient outputs lie in N_F. To
its left are at most three radial quotients, whose coefficient
matrices number at most 45 times binom(16,11)=196560 over
degrees zero to five. As in PAIR-CHARGED, taking scalar
coefficients and finally projecting to P proves (2). Neither
the split factors nor H are required to commute.

## B3. Actual null rank

Let s_C be the rank of the horizontal concatenation of the
compressed C entries on the geometric generic cone. By B1
it is also the joint rank for F there. All F columns start
at order at least two on t u for a generic null u. Applying
the saturated lattice argument of PAIR-CHARGED B3 after
dividing by t² yields

    dim N_F <= sum_(k=2..7) (k-1)
             [binom(10+k,10)-binom(8+k,10)] s_C
            = 147993 s_C.

The screen is intrinsically e-perp modulo the line of e. Its
rotation group acts on the bivector dual as the adjoint of
the simple Lie algebra so(9). The orbit of every nonzero
screen functional thus spans all 36, even for a null blade.
Choose 36 conjugates as a basis. By PAIR-CHARGED B1 they
act through conjugate compressed matrices and the same
joint rank holds at every geometric punctured null point.
For any such D,

    rank(H D H) >= dim P E / [36 x 147993 x (1+b+b²+b³)].

Now use PAIR-PRICE B3 and B5, adding coefficient dimensions
before the transfer in the union case. The unchanged ambient
upper bounds prove A. Equivalently, the map from the 45-dimensional
dual to compressed operators is injective for all sufficiently
large bands and its least nonzero rank has the same order as
the ambient band. This does not mean a single operator has
full rank or that the common kernel is zero.

## C. Checks and limits

[Reader](pairscreen-handoff.py) and [receipt](ten_pairscreen.log).
The reader checks (1) on an exact exterior-algebra control with
both terms nonzero, verifies the screen isolation and a mutation
omitting the factor five, and checks the new degree and rank
constants. The proof uses the symbolic identities, not the
sample as a generic certificate. This screen refinement is
additional to the Sol hand checks of the two preceding stages.
