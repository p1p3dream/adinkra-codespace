# Eleven signed possibilities on L39 with direct visibility

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract

In addition to [M5-L39](M5-L39.md), assume direct visibility
(K=0). No finite spectral generation at zero. At full bracket
rank, in the two plane parameters there, the twist on the connected
SO torus must lie in

    (0,0),  +/-(0,1),  +/-(1,-1),  +/-(1,1),  +/-(1,2),  +/-(1,3).

These are necessary labels, not a count of orbits or realizations.
The previous polynomiality result alone placed no such bound.

## B1. Set up the nonnegative sequence

All spin-label characters have integral exponents in the two
parameters because the sum of the five plane weights is even.
The plane torus therefore lifts to Spin (an angle circuit contributes
the spin sign to the sum of its winding numbers). Use the sixteen
signs of even negative count as one representative per reciprocal
pair of labels. Their sum is zero. They include a zero label:
the third plane weight equals half the sum, so change its sign
or use the complementary sign assignment. For a nonsingular
bracket one can always polarize with these weights: reciprocal
spaces pair perfectly, and either side of the zero space takes
half its dimension. Write F for the even exterior character.
The odd one is identical by toggling a zero-weight letter.
Complementation preserves parity and negates each subset weight,
so the two signs of a twist have the same constant coefficient.

The Clifford module on a geometric simple is the exterior simple
times a line on the lift torus, with integral twist mu. Indeed the
torus action after removing the implementer commutes with the full
matrix algebra; the spin kernel acts up to sign by parity and the
full preimage is abelian. Thus its c-even trace is G=x^mu F
in two-variable notation. Let p_n be the coefficients of (1)
of M5-LOCAL with test 1. All p_n are nonnegative: by rational
conjugacy the test gives equal coefficients on the factors, and
their sum is twice the actual vertex harmonic multiplicity
(M5-POLES B1 and K=0). By radial convergence at one their sum
is twice the constant coefficient of G. We show it cannot vanish.

## B2. Why unbounded twists cannot hide in a zero series

For each of the five plane weights w_i put

    D_i = (1-t)^2 / ((1-t x^w_i)(1-t x^(-w_i))),    0<t<1.

The generating series multiplied by t^5/(1+t) is the constant
term of G times product(1-D_i). Write epsilon=1-t. Each D_i is
between zero and one. Pair products have integral
(epsilon/(1+t))^2 by independence of the two torus coordinates
(the integer map of nonzero determinant is onto). Thus higher
products contribute at most O(epsilon^2). For a single factor

    CT(G D_i) = epsilon/(1+t) sum_j G_(-j w_i) t^|j|.

If the series and CT(G) were both zero, nonnegativity of the
Fourier coefficients of G would force each single sum to be
identically zero by taking the first-order term. It remains to
test R=product(1-D_i)-1+sum D_i.

For any selected pair i,j,

    D_i D_j <= R <= sum_(a<b) D_a D_b.

Indeed take independent Bernoulli trials with these probabilities;
R is the expected excess of the success count over one, floored
at zero. Normalized by epsilon squared, each pair measure tends
to 1/4 times uniform probability on the simultaneous kernel of
the two characters. This follows from the geometric series for
D_i: the normalized pair Fourier coefficients tend to 1/4 on
the generated lattice and zero elsewhere, or from the two
one-variable Poisson kernels.

Consequently every subsequential limit of R times normalized
Haar divided by epsilon squared is a positive measure supported
on the union of those finite kernels, with mass at least 1/4
at identity (use the first two weights). Such limits exist by
the upper bound and compactness. The only nonidentity locations
are one order-two point, two order-three points, and two order-four
points. The F values there are respectively 0, 8 and 0 by the
integer reader. The twist cannot change their absolute values.
Total limiting mass is at most 10/4. The real integral against
G is therefore at least

    32768/4 - 8(10/4) > 0.

This contradicts a zero series. Hence -mu must occur in F, a
finite set. This second-order argument is necessary: scanning
only the support without it would not justify a bound.

## C. Finite filter

[ten_m5l39twist.rs](ten_m5l39twist.rs) enumerates all subsets
and checks equal parity characters. Each pair kernel has order
at most four by the determinant bound in M5-L39. The reader
lists residues at all nonidentity intersections. It then expands
the determinant numerator, 1+t and the ten geometric series
through degree 22 over the integers. Among all 229 possible
weights, nonnegativity through this degree and the Abel upper
bound on the prefix leave exactly the eleven signed labels above.
[Output](ten_m5l39twist.log). An initial equality assertion on
the prefix failed (1076 rather than 1094); the displayed reader
uses only the valid inequality. No claim of series termination
at 22 or of all-box positivity is made. M5-L39 proves termination
at some degree, not that cutoff.
