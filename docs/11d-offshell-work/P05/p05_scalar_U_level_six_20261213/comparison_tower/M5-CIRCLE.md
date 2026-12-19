# Rank-one stabilizers inside the plane torus: exclusion

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Scope

Under [M5-POLES](M5-POLES.md) A, all 105 rank-one rows of
[M5-FLATS](M5-FLATS.md) fail the strong test over rational T if the
**whole** spectral stabilizer is contained in a maximal torus of
Spin(10), even if disconnected. This includes regular semisimple Z.
No hypothesis of full bracket rank, vertex finiteness over tensor
coordinates, or positivity. It does not by itself exclude a component
acting outside that torus.

A connected rank-one stabilizer passing the vector test must be a
circle. Otherwise its Lie algebra is su(2); absence of zero weights
allows only odd highest weights, whose invariant forms are alternating
(the symmetric powers of the defining alternating doublet have this
sign). Each then has even dimension and must occur with even
multiplicity in an orthogonal representation, inconsistent with ten.

## B1. Reduce to a circle and a prime-power phase

Work in the SO image Hbar of the full toral stabilizer H.
Its connected part has primitive rotation speeds m=(m_1,...,m_5),
written positive by orienting the planes, and none zero. Signed
permutation changes here do not affect the symmetric tests. Even
an odd flip can be replaced on the Lie line by its negative.
We will use an odd prime power N, z a primitive N-th root, and

    h = (z^m_1,...,z^m_5).

The precise hypotheses on this choice are:

1. No m_i vanishes modulo N. Some m_i and m_j are opposite modulo N.
2. The only elements of Hbar with the same **unordered** list of
   x_i+x_i^(-1) as h are h and its inverse.

B4 verifies existence on every row, accounting for components.
The projection to spin-centre-even U_+ in M5-POLES is still valid.
Its dimension is a positive power of two for this toral case.
For detail, remove non-self-inverse pairs of active H characters by
the honest exterior representation on one from each pair. After
this matrix factor the remaining labels are orthogonal involutions
(after rescaling) acted on by signs. In the remaining simple module
the subgroup of H fixing all these labels acts by scalars. Choose
lifts of generators of the resulting elementary two-group and
rescale to involutions. They commute with each other, commute or
anticommute with the orthogonal letters, and together with these
letters generate a finite two-group of operators (reorder words).
Parity introduces no extra factor: the product of parity and the
spin centre is scalar. The remaining representation is simple for
this group and has two-power dimension. Equivalently, diagonalize
a maximal commuting set of word operators including scalar signs:
the other words permute its eigenspaces and the stabilizer of an
eigencharacter commutes with that set, so acts by scalars there.
Each eigenspace is a line by simplicity. The active nonzero bracket
exchanges central halves by an invertible letter.

## B2. Isolate one singular class in the harmonic test

Choose a phase lambda=z^m_i with the opposite present. Put
t=(1-epsilon)/lambda, epsilon positive. In the integral (1) of
M5-POLES only elements with eigenvalue lambda can become singular.
There are finitely many: each component is a translate of the
circle and all speeds are nonzero. Choose a symmetric polynomial
test in the y_i=x_i+x_i^(-1) taking value one on the target list
and vanishing to order at least ten on every other singular list.
This is ordinary polynomial interpolation on the elementary
symmetric coordinates, raising separating factors to high powers.
Complex linear combinations of the permitted tests are sufficient.
The other neighborhoods are then uniformly bounded: at most five
vanishing denominators per point since lambda is not real, each
with size comparable to epsilon plus angular distance.

At h let q>=2 eigenvalues equal lambda with signed speeds b_1,...,b_q.
Both signs occur. In a local angular variable theta the corresponding
denominators are 1-(1-epsilon) exp(i b_j theta). Multiply the
integral by epsilon^(q-1), set theta=epsilon u, and take the limit.
The integrable majorant is a constant times (1+|u|)^(-q) on a
sufficiently small rescaled neighborhood. The local limit is the
remaining numerator and inverse nonsingular factors at the point,
times the positive Haar constant and

    integral_R product_j (1-i b_j u)^(-1) du > 0.

Indeed this is 2 pi times the density at zero of the sum of
independent signed exponential variables b_j X_j of unit initial
rate, by Fourier inversion. The positive and negative groups have
strictly positive densities of their magnitudes on the positive
half-line, and the overlap integral is positive.

At h inverse the speeds change sign, so the integral is identical.
All the noncharacter factors are identical as well by the common
eigenvalue list, and nonzero since there is no eigenvalue one and
lambda is not -1. The remaining sum is

    chi_(U_+)(h) + chi_(U_+)(h inverse).

Modulo 1-z this is twice dim U_+, nonzero because N is an odd
prime power (the cyclotomic polynomial takes value its prime at 1).
Thus the limit is nonzero. This contradicts the polynomiality of
(1) even on a single geometric factor, by the conjugate-factor
argument there.

## B3. Why the component check matters

Inside the ambient SO torus, the full Hbar is the common kernel
of the occupied weights of the tensor tuple. These are signed
rows on two, three, four or five planes; at least one is odd.
Their lattice has rank four. Choose an independent set of four
including an odd row. Its index in the saturated lattice m-perp
is the gcd of its maximal minors: the cofactor vector is a
multiple of primitive m, so it suffices to divide the absolute
minor deleting the first column by m_1. The order of the component
group of Hbar divides this index, since adding the other equations
leaves the identity circle fixed.

When the prime of N does not divide the index, any element with
the target list has order N and lies on the identity circle. By
primitivity it then has parameter z^a. Testing the sorted list
of least absolute residues of a m modulo N for a up to floor(N/2)
suffices to exclude all a other than +/-1. Without the index
argument this test alone would not suffice for disconnected H.

## B4. Integer checks of the hypotheses

[ten_m5circle.rs](ten_m5circle.rs) reads the one-based flat list,
recovers primitive m by clearing denominators, and searches N in
3,5,7,9,11,13,17,19. Each row has at least one choice passing
B1(1) and the connected list test. For every possible independent
four-row selection with an odd row it checks existence of a
choice prime to the index (the choice can depend on the selection).
[Log](ten_m5circle.log): 102 rows clear this test unconditionally.

The three flagged rows 156, 170 and 171 have speeds 11122, 11222,
11112 respectively. Use N=3. All five eigenvalue pairs have
y_i=-1, so any candidate element is given by a sign vector modulo
three. [ten_m5index.rs](ten_m5index.rs) tries the 30 sign vectors
other than +/-m for each row. Among signed rows perpendicular to
m over the integers and annihilating that alternative modulo three,
the maximum rank when an odd row is available is **three** in
each case ([log](ten_m5index.log)). Four are required. Thus no
extra element has this list, even when the component order shares
the prime. This proves B1(2) and closes all three exceptions.

## C. Reproducibility

The readers test integer frequencies, finite weight supports and
component indices, not a numerical approximation to a residue.
The contradiction uses the exact local integral in B2 and the
arbitrary virtual tensor tests, not finite-order truncation of
the harmonic series.
