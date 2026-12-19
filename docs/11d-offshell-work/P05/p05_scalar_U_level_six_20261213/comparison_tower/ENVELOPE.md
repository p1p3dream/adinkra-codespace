# Four possible vacuum asymmetries, with no dimension cutoff

Assume [the neutral Ward test](RECIPROCITY.md) throughout. Use full
torus characters; write [v] for a weight monomial, * for weight negation,
X=(1,1,1,1,1), and h for total height. Write P for the character of the
six-pair vacuum of H(K). Put R(C)=C-[-4X]C*. A necessary condition is

    R(P) = R( (1-d)[0] - d[-X]
               + a sum_i ([-X-2e_i] + [-2X+2e_i]) ),   d,a in {0,1}.

The symmetry centre in this formula is the vacuum centre -2X, not
the centre of the auxiliary form. This does not bound the symmetric
part of P. None of the four differences is asserted to be realized.

## Use the second charge before counting

Write q for the charge on the top exterior label, of weight -X.
On H(K) it has a conjugate creator and is acyclic. On H(A), its
homology at height 20 vanishes: heights 25,20,15 are identified
with H(K) by the natural maps, since neither H(N) nor H(W) nor
their relevant shifts intervene. These are module maps for q up
to the suspension sign. Adjointness first descends through Q_x
and then q, so q-homology at -20 vanishes as well.

Suppose D[-15]=0 in the height notation of RECIPROCITY. Lift the
nonzero class in H(N) at -20 to H(M) at -20. Its q-image lies at
-25, identified with H(K) there and at -30. It is a q-cycle,
so subtract from the lift the image of a q-primitive in H(K) at
-20. This makes the lift a cycle without changing its projection.
The heights -15,-20,-25 in H(M) map isomorphically to those in
H(A), since W is short. The lift must now be a q-boundary. Project
the primitive back to H(N) at -15: its nonzero image gives D[-10]=0.
The converse follows from the literal odd-coordinate arrow already
checked. Thus both dimensions equal the bit d. In particular the
contrast at 15 is always +1 or -1.

## Finite division even for an unbounded kernel

Let f be the full exterior character on X and X-2e_i, and let
b=[X]H(N)+H(W), B=D+I. Here symbols for homology denote ordinary
characters with both parities counted positively. Then 0 <= B <= b
weightwise. The same two exact sequences as before imply

    f R(P) = ([-X] b)* - [-X] b + (1+[-X])(B-B* [X]).

In particular the support of R(P) is between heights -20 and 0,
since f has unique extreme monomials 1 and [4X]. Above height ten
the only needed B rows are at heights

    -15, -12, -10, -9, -8, -7, -6.

By the reference and symbol tables these are, in order, a singlet,
a five, a singlet, an exterior square, a five, two identical fives
and an exterior cube, allowing duals. Each is one Weyl orbit of
weights with the displayed multiplicity; the two singlet choices
are the same bit d. Thus there are 96 initial choices, allowing any
mixing. No lower B terms are set to zero as an assumption.

[The solver](envelope.rs) subtracts these known contributions,
then divides at heights 20 down through 11 by the leading monomial
[4X], inserting each reflected negative partner at once. At height
10 the remaining known right side is invariant under v -> 4X-v
(checked on every choice). The only undetermined B contribution
there is from B at height -5. Its available representation is
1 + adjoint from the reference and nothing from H(W), so every
allowed subrepresentation is self-dual under SL5. Its contribution
is also invariant under that reflection. The central slice of R(P),
translated by 4X, is anti-invariant and must therefore vanish.

The residual to remove is Z(v)+Z(v+X) with Z(v)=B(X-v)-B(v) for the
still unknown rows. Descend to height three, filling the partner at
X-v with the negative. The necessary box is -b(v) <= Z(v) <= b(X-v).
All remaining coefficients must cancel. The [eight survivors](envelope.log)
agree weight by weight with the displayed formula except that the
two fundamental terms can initially have independent bits alpha,beta.
This is a relaxation: it does not presume every box solution is an
image of a map.

## Separate ray Euler check

Restrict to SL3 x SL2 and evaluate the last-two half-height variable
at -1. The grading is integral on spin weights. Every ray differential
on the vacuum raises this grading by one, so its evaluation is unchanged
on successive pages. Let C denote the evaluated smooth nine-pair
vacuum and R3 the standard triple of SL3. The extra three creator
directions have degree one. Hence the evaluated P equals
(R3* - R3) C. This uses cancellation of the common Fock factor in
the character ring **before** evaluation, not division at a zero.
The reflected difference therefore evaluates to
(R3* - R3)(C+C*). Each singlet difference evaluates to zero and the
two fundamental differences each evaluate to R3-R3*: the last-two
doublets cancel. Cancel the nonzero triple difference in the Laurent
character domain and take dimensions. Twice the signed dimension
of C equals -(alpha+beta). Thus alpha=beta, giving the four cases.

This calculation tests the necessity of reciprocity, not sufficiency,
and uses no new physical evaluation. It applies only with the stated
metric gauge, comparison and pairing hypotheses.
