# A bounded character test for L53 and L55

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract

Under [DIRAC-WALL](DIRAC-WALL.md) A with **direct visibility K=0**,
neither row can occur. No bound on generator count at the vertex,
bracket corank, or number of rationally exchanged factors. This
excludes them before equations. With just finite K the seven
divisibility requirement remains, but this proof does not give
the two exclusions.

## B1. A low test must see the fibre

Use [M5-ROOTS](M5-ROOTS.md) B1,B4. The SO image is connected:
the induced action group on the two-torus has order at most two
and the required root reflection uses both elements. A component
centralizing the torus has a representative diagonalized with it;
the occupied weights have saturation index one on every independent
basis including an odd row, by ten_m5local, so the diagonal kernel
is connected. Here a basis is extracted from the occupied rows,
starting with an odd one; the kernel has exactly the torus dimension.
The full spin preimage adds at most the central sign. Thus use the
SU(2) coroot and centre circle cover and the c-even character U
of one geometric simple. U is nonzero by an invertible odd letter.
The plane weights in these parameters (variables x,z) are:

    53: (1,1), (-1,1), (0,-2), (-1,2), (-1,-2)
    55: (1,3), (0,-2), (1,-3), (-2,2), (-2,-2).

Both have no proportional pair. In 55 every SO weight (a,b)
has a+b even: (-1,-1) acts trivially on the ten-space.

For every honest tensor test f of G, (1) of [M5-LOCAL](M5-LOCAL.md)
has nonnegative coefficients by [M5-POLES](M5-POLES.md) B1,
including equality across conjugates. At t=1 its sum is twice
the invariant multiplicity in U times f by the bounded determinant
ratio and almost-everywhere convergence. In particular **if no
invariant, then every coefficient vanishes**. Write b=1 on 53
and b=2 on 55. Suppose no tensor test with first coordinate at
most b has an invariant. Test instead by the polynomial

    sum_{i<j, s,r=+/-1} product_{u other than s e_i,r e_j} (1-t X^u),

where u runs through the ten signed coordinate weights before
restriction. On 55 also multiply by the ten-vector character
(sum of those ten monomials, the restricted eleven-vector minus 1).
Every t coefficient is signed-permutation invariant and supported
in the cube [-b,b]^5, hence a virtual sum of just the allowed
tests by highest-weight subtraction. So the resulting series is
zero. We show the opposite.

## B2. A last nonzero coefficient

Cancel the eight selected factors and remove the common 1+t.
Use constant terms with SU(2) Weyl density. Apart from a positive
constant the common numerator is

    N = U (2-x^2-x^-2) product_i (2-X^w_i-X^-w_i)

times the extra ten-vector on 55. We may average U with its
inverse since the test is invariant under inversion. U now has
nonnegative coefficients and is invariant under each coordinate
reflection (use SU(2) for x). So is its support. Use the numerator
weight m, rather than -m, by inversion. For a signed pair u,v
from distinct planes its contribution at m occurs just if
m=i u+j v with i,j nonnegative integers, at t-degree i+j=lambda.m
where lambda takes value 1 on both u and v. This is a finite
sum. The plane multiset and numerator are invariant under the two
reflections; take absolute slopes.

On 53 every absolute slope is coordinatewise bounded by (3,2),
attained by (1,-1),(-1,2). On 55 the two upper bounds are
(5/2,1/2) for (1,-3),(0,2), and (5/4,3/4) for (2,-2),(-1,3).
The reader checks the dominance list by the two-by-two inverse.
For these maximal slopes take the sum of the individual maxima
on the factors of N. A nonmaximal slope has strictly smaller
such sum: all support functions are nondecreasing in the positive
quadrant by reflection symmetry, and the Weyl and vertical plane
factors give strict growth in their respective coordinates.
On 55 the gap to a dominating slope exceeds 1/2: already the sum
of absolute plane values plus twice the horizontal coordinate is
21 and 13.5 respectively at the two maxima, and at most 10 at any
other slope (see the explicit list in the log). At a maximal slope
all five plane values and the Weyl exponent are nonzero. The
six leading minus signs give positive coefficients, not cancellation.
All top weights lie in the positive quadrant and both chosen
pair rays enclose that quadrant. The listed pairs are the only
ones at those normals, by taking the five absolute plane values.

On 53 the pair is unimodular. On 55 the first pair generates
the equal-parity lattice. For the second pair the index in that
lattice is two, and membership is precisely integrality of
(5a+3b)/4 (e.g. the weight (0,2) fails). Take the floor of
the maximum for this slope. If half a step is lost, change
the extra ten-vector from value 4 to 7/2. This stays in the
quadrant and gives the required lattice point. No negative sign
can enter at that degree: the least loss on a determinant factor
is 1 and on the Weyl factor is 5/2. The top of U, or any of its
weights within 1/2 of the top, is in the closed quadrant by
reflection. On the extra ten-vector the two specified choices
are (2,2) and (1,3). Thus the largest attainable degree has
positive coefficient even in a tie. Contradiction. Some allowed
low test must see U.

## B3. Exhaustion independent of bracket degeneracy

Remove the radical of the bracket, which kills a simple fibre.
Decompose the active quotient under SU(2) and the centre. For each
positive centre weight use any subset of its simple strings and
the dual negative strings. At centre zero the only nontrivial
possibility here is two copies of the doublet on 53; these occur
together or not at all by the symmetric form. Choose one as
creation space if present. There are also at most two neutral
singlets. The even Clifford field character, up to one centre
shift and residual SU(2) factor, is therefore one of:

* even or odd subsets of the chosen creation weights;
* all subsets if at least one neutral singlet is active.

Indeed adjoining c (parity) to the active Clifford generators
gives a matrix block or two matrix blocks. A neutral invertible
letter interchanges parities without changing weight. With none,
use exterior parity up to interchange. The connected group acts
on the matrix part by the exterior implementation and on the
residual space by one simple type, since distinct residual types
give submodules and c is already included. This also follows
on the simply connected Lie cover; the total centre shift is
integral since U is an SO character and all creation weights
are integral. No subset is assumed geometrically realizable.

Write F for this subset character, j for residual highest label,
-y for the centre shift. Then j+1 is a multiple of seven by
M5-ROOTS. By B1 we need

    j <= max_h(F) + b sum |h_i|,
    min_z(F) - b sum |z_i| <= y <= max_z(F) + b sum |z_i|.

This is because a restricted test lies in that coordinate
rectangle and an SU(2) invariant requires an entire j string
in F times the test. Impose equal parity on 55. For the trivial
test the degree-n coefficient is the difference at (j,y)
and (j+2,y) of F times the determinant numerator times Res H_n.
Its prefix must be nonnegative termwise, with total at most twice
the same difference on F alone. Neither condition uses vanishing
modulo a prime.

## C. Execution

[Reader](ten_m5sevens.rs), [exact output](ten_m5sevens.log).
The first compile needed an explicit integer type. The checked
reader builds the spin strings from all 32 signs, deduplicates
only identical subset characters, and guards integer overflow.
On 53 all 28,676 cases fail by degree 4. On 55 all 13,689
fail by degree 9. Bounds come from the virtual pair test, not
an experimental cutoff on twists. The finite checks do not
justify replacing direct visibility by a finite error.

Sol hand check 01a27608-dde8-7373-bf45-2331d62b13ab covers the
virtual test and top-degree argument, not the reader run.
