# All rank-one stabilizers, including components outside the torus

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Result

Under [M5-POLES](M5-POLES.md) A, **none of the 105 rank-one
flats** can occur. This extends [M5-CIRCLE](M5-CIRCLE.md) beyond
the toral case. No requirement of regular Z, full Clifford rank,
or finite generation over central variables at zero.

## B1. One phase for every possible diagonalization

The connected SO image is a circle S by M5-CIRCLE A. Use the odd
prime power N and phase profile of that proof, but choose N **before**
diagonalizing any extra component. The earlier per-basis test alone
would be insufficient. [ten_m5uniform.rs](ten_m5uniform.rs) takes
the complete index sets and candidate lists from ten_m5circle.log.
For each of 102 rows, one N works simultaneously for **every**
possible index. [Log](ten_m5uniform.log).

Indeed let a have the target eigenvalue list. It has order N in
the SO image and so must centralize S: Aut(S) has order two.
The centralizer in SO is a product of unitary groups on the
equal-speed blocks. Thus a and S can be simultaneously diagonalized
there. In this new frame the occupied weights can change, but their
common Lie kernel is still exactly Lie(S), by maximality of S.
There is still an odd row from B. The index of any independent
selection including one such row belongs to the **same exhaustive
list**, since the enumeration allowed every weight perpendicular
to m. The intersection with this particular diagonal torus has
component order prime to N by B3 of M5-CIRCLE. Hence a belongs
to S and the connected profile test applies. No assertion that
the entire component group has order prime to N is needed.

For the other three rows use N=3. In each possible simultaneous
frame the all-sign test in ten_m5index.log excludes every alternative
to +/-m, independently of which basis of occupied rows was used.
Thus the same two-point isolation holds on the full SO subgroup.

On a component centralizing S the singular points at the chosen
phase are finite as before (simultaneous diagonalization). On a
component inverting S the entire coset of S is a single S-conjugacy
class, by surjectivity of squaring on S. Its list is constant and
not the target. The same symmetric interpolation therefore makes
its contribution identically zero. Haar measure assigns a common
positive factor to the two desired local integrals on S.

## B2. Removing component multiplicity before the congruence

For a simple geometric fibre U let c be the spin centre -1.
The letters on the nondegenerate quotient together with c generate
the complex Clifford algebra on the active space plus one orthogonal
unit: c anticommutes with every letter. This allows either one or
two matrix blocks, with simple dimensions powers of two. The grading
is c up to sign as in M5-POLES. Restrict to this algebra and the
connected circle upstairs.

More explicitly, for a generator of the Lie circle let D denote
its infinitesimal action. Subtract the canonical Clifford bivector
implementing its skew action on the active labels (and zero on
the extra unit). In orthonormal Clifford generators with square
one it is (1/4) sum A_ij gamma_i gamma_j for skew matrix A:
the commutator with gamma_k is sum A_ik gamma_i. The difference
D0 commutes with the matrix algebra. It is semisimple, since D
and its implementer commute and are semisimple for a compact
circle (diagonalize into two-plane rotations). This Lie calculation
avoids assuming a chosen lift around the circle is single valued.

Types for the restricted action are thus a Clifford block and a
scalar eigenvalue of D0; exponentiation determines the connected
action. Components permute the blocks and preserve or negate D0 by
naturality of the bivector and the action on Lie(S). The permutations
of the type labels factor through a subgroup of the product of two
order-two groups. Since a union of entire orbits gives a joint
submodule, the occurring types form one orbit of size 1, 2 or 4,
with equal multiplicity b. On each block c has equal positive and
negative dimensions because an invertible active charge exchanges
them. The active space is nonzero by the ordinary vector channel.

At the two selected points one can use lifts in the connected
circle upstairs. Divide the trace sum on U_+ by the common positive
integer b **before** reducing modulo 1-z. Each c-even block sees
an element of order dividing N, since any ambiguity in the lift
is c. The reduced sum is twice the orbit size times the c-even
block dimension, a power of two, nonzero modulo the odd prime.
Thus the leading pole cannot cancel even when b contains that
prime. The analytic limit and polynomiality contradiction in
M5-CIRCLE B2 apply without further changes.

## C. Checks

Sol hand review 01a275d4-08e8-73e1-95b3-fd8b19fa5144 checked the
circle limit and supplied the common-multiplicity argument. It
flagged the per-basis quantifier. The subsequent uniform-prime
reader and the three separate sign checks are the extra certificates
used here. The input to the uniform reader must be the complete
105-row output, not just the three flagged lines.
