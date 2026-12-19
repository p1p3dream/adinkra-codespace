# A restriction on all infinite central spectra with a visible vertex

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract and conclusion

Use the algebraic version of [PAIR-TOWER](PAIR-TOWER.md), over
rational T, countably or arbitrarily many algebraic auxiliaries,
locally finite Spin action, torsion-free fields L after gauge,
ordinary vector channel and commuting two- and five-form channels
Z in the 32-charge bracket. Assume infinite generic dimension,
finite-dimensional invisible space K at zero, **at least one nonzero
regular row on sections**, and no proper nonzero invariant generic
subspace. These last two conditions follow respectively from direct
visibility with a nonempty field vertex, and the **stronger** rank
test, not the smaller-cardinal-rank test. No equation or wave
assumption is needed for this obstruction.

At geometric generic momentum let H be the Spin(10) stabilizer of
a central spectral point. A necessary condition is that a maximal
torus of the identity component of H have **no zero weight on the
ten-vector**. In particular finite H, stabilizers fixing a vector,
and the incidence orbit in PAIR-TOWER B3 are excluded. The
transverse vector obtained by contracting p with Z₂ must vanish
there. This does not rule out all spectra, for instance the
torus condition by itself does not exclude regular semisimple
transverse bivectors.

## B1. Why the generic character is induced

Work first on the generic norm shell over Q(r), r=p². It is
geometrically homogeneous. The shell module is simple for Spin,
the coordinate ring and Q together. Indeed any equivariant
subquotient torsion over the shell coordinate ring vanishes:
each element is in a finite Spin span generating a coherent
torsion submodule, whose support cannot contain an orbit.
Thus generic simplicity passes to the shell by localizing and
contracting. The central channels are extracted from the bracket.
The shell module is finite over the commutative polynomial
extension by their coordinates: take one finite Spin span and
at most 2^32 ordered charge words over this ring, then apply
simplicity.

Over an algebraic closure, choose a closed Spin orbit in the
support in the space of (p,Z). The finite union of its Galois
conjugates is closed and defined over Q(r): defining equations
use only finitely many algebraic coefficients. Its ideal times
the module is proper by Nakayama and is invariant over Q(r).
It must be zero. Thus the geometric support consists of finitely
many closed orbits with no thickening. Each part is a vector
bundle by generic freeness and transitivity. At fixed generic p
these give closed Spin(10) orbits in the tensor coordinates.
The little-group module X of the fields (not a stripped Clifford
multiplicity) is their direct sum of algebraic section spaces
Ind_H E with finite stabilizer fibres E. In particular all its
little-group multiplicities are finite by evaluation at a point.

One may work over complex numbers for these character arguments,
taking the norm transcendental. Choose compact forms G=Spin(11)
and D=Spin(10). Each closed complex little-group orbit admits
a representative of minimal Hermitian norm for a D-invariant
norm. Its stabilizer is the complexification of a compact one:
in a polar decomposition k exp(iA) fixing that representative,
the squared norm along exp(itA) is convex and equal to its
minimum at 0 and 1. The spectral expansion forces A to kill
the vector and then k fixes it too. Hence compact stabilizer
character integration computes the same multiplicities.
The zero-weight condition is unchanged by Galois conjugacy
(it can be tested by whether det(1-h) vanishes identically
on the connected stabilizer).

## B2. Why X agrees with a restriction up to finite error

Let V=L/mL and use Res from G to D. In multiplicities,

    Res(V/K) <= X <= Res V.

For the lower bound lift any finite Spin space from V/K. Its
separating rows have a unit minor at zero, giving generic
independence. This also shows Res V is admissible (finite
multiplicities), since K is finite. For the upper bound the
common section kernel of **all** local rows is invariant and
proper, so zero by torsion-freeness and generic simplicity.
In particular every finite fraction-independent tuple in L
admits a nonzero maximal minor of row values.

Here are details of the ray specialization for the upper bound.
Take p=t v where the coordinates of v are independent indeterminates
and t a further indeterminate. T embeds in this field; extend the
constants of the v-space to their algebraic closure. The stabilizer
of v fixes t v. For arbitrarily many finite tests use finite
Spin spans in L projecting to the desired generic little-group
types. They suffice since all generic vectors are finite linear
combinations of images of L. The row family separates each such
finite generic image also after field extension (select finitely
many rows on its original fraction span).

Choose an equivariant vector-space lift of V into L by local
finiteness and reductivity. Modulo m^j its lifts generate for
every j, by iteration, without finite generation. For a fixed
D-type tau project these expressions onto tau after substituting
t v. This projection commutes with evaluation of polynomial
coefficients at t v because the stabilizer fixes v. More explicitly,
use the equivariant map from finite polynomial coefficients
tensored with lifts to L, and project the preimage and the error
before substitution. Terms from m^j remain of order at least j
under every local row. After substitution only tau lifts survive
in the projected sums. This does not assume the rows equivariant.
The number of independent such lift vectors is at most
dim(tau) times its multiplicity in Res V. Every larger row minor
on tau vectors is therefore zero modulo t^j for every j, hence
identically zero. It suffices to take tau vectors in the finite
spans over the v-constants, since their scalar extensions span
the generic tau spaces. Row separation proves the upper bound.

Consequently X = Res V - C with C a nonnegative finite character,
and V has infinitely many distinct highest weights.

## B3. Half-spin difference and the connected-stabilizer test

Write Delta = 16+ minus 16-. In **undoubled** orthogonal labels
for B5 the Weyl formula gives

    Delta Res V_a = D_(a+rho) - D_flip(a+rho),    rho=(1/2,...,1/2).

Here rho is the difference of the two Weyl vectors, flip reverses
only the last coordinate, and D_b denotes a D5 simple. Indeed the
extra short-root denominator is Delta and the signed Weyl sum
splits by even versus odd sign changes. These endpoint pairs
are disjoint across a and have opposite signs. The identities
are coefficientwise valid for admissible restrictions since
tensoring by a finite type preserves admissibility.

If H fixes a nonzero ten-vector of nonzero norm, the two half
spinors restrict equally by Clifford multiplication, so Delta X
is zero, impossible by the infinitely many endpoints. More
generally suppose the connected stabilizer torus has a zero
weight. Then Delta vanishes on the entire compact identity
component: every element there fixes a vector and is conjugate
into that torus. This also handles a fixed complex vector via
the compact real form. For disconnected stabilizers the following
test avoids assuming Delta vanishes on other components.

Let J = 1 + the spinor 32 of G. Its dimension is 33, its
character is real, and its absolute value is strictly less than
33 away from the identity by faithfulness and the trivial summand.
Use the positive quadratic D-Casimir operator on characters.
Choose a real polynomial P which is the product of squared
linear factors at all Casimirs of Delta C (or P=1 if empty).
It kills that finite error, is nonnegative everywhere and takes
the same value on flipped endpoints. Pair Delta X with

    P(Casimir) (Delta Res J^tensor n).

By B2 and the endpoint formula this is a sum of nonnegative
terms, twice the products of the two B5 multiplicities weighted
by P. Fix one V_a present outside the finite Casimir zeros.
Its multiplicity in J^tensor n is at least a positive constant
times 33^n n^(-55/2) for large n. Indeed integrate its conjugate
character against the n-th power on G: on a fixed small ball
both characters have positive real part and J is real; on the
ball of radius 1/sqrt(n), J is at least 33-O(1/n) and Haar
volume is comparable to n^(-55/2). Outside the fixed ball the
absolute contribution is exponentially smaller.

By B1 and Frobenius reciprocity the same pairing integrates the
test character restricted to the compact stabilizers against
their finite E characters with a factor of Delta (or its
conjugate) **outside** the differential operator. Thus the
identity components give zero. On the remaining compact
components the n-th power, even after any fixed number of
derivatives, is O(poly(n) (33-epsilon)^n) for some epsilon>0,
by the product rule. This contradicts the lower bound. Hence
a generic spectral stabilizer must pass the stated torus test.

## C. Controls

[ten_diracwall.rs](ten_diracwall.rs) uses D5 minuscule tensoring
over whole interlacing boxes rather than signed Weyl division.
It checked all 714 B5 labels through doubled first coordinate
12, with 17,017 branches. [Log](ten_diracwall.log). The Weyl
identity and compact-integral proof above are not extrapolations
from this finite check.

Sol turn 01a275a8-c0d6-7272-b191-5084a96fce23 checked B2 and B3
assuming compact character induction. The closed-orbit reduction
and minimal-norm justification in B1 are additional arguments,
not a claim about arbitrary nonreductive stabilizers. No step
requires Clifford multiplication by an isotropic vector to be
invertible.
