# No line of the 4224 pencil gives a free image

Use the assumptions and normalized pair of row banks of
[RESONANCE](RESONANCE.md). The result here concerns a single
nonzero line x:y, allowing any repeats of that line. It does not
include both independent images at once. The proof is over the
complexified momentum germ, not a survey of rational slopes.

## Two facts at the vertex

On the non-null parity ray, keep doubled torus weight (11,11,9,1)
in the first four slots. Its grade is 16. The last short root gives
a transverse SL(2), fixing those four slots, though not the ray.
In each last weight h let F_h be the map at unit parity momentum
from raw symmetric cubics times exterior theta. Using the raw cover
is legitimate: it surjects onto the cubic coefficients, leaving
the image unchanged. The counts are

    h    theta14  theta16  theta18    total   target
    1       25       55       25       105      104
    3       15       32       15        62       62.

There are no other source degrees at these weights. The upper
bound 6 on coefficient grade means no exterior grade below 10 is
needed. For the target, two descents from the top grade 6 suffice:
use all simple dual lowerings, counting only the fourth root against
this budget. The two copies have matching words, since their highest
rows identify copies of the same irreducible. The grade counts
4,24,96 are independent before inserting the derivatives.

Write P for projection to theta degree 14 on the source, E for
the last simple raise (replace an unset high bit by a set one, on
each polynomial or exterior slot, with exterior reordering signs).
Freeness would imply

    F_1 v = 0,  F_3 u = 0,  P u = E P v                 (1)

has a solution with v nonzero. Indeed ker F_1 is nonzero by the
counts. If a nonzero v there has P v = 0, take u = 0. Otherwise
scale the components of v in degrees 14,16,18 by 1,t,t^2. This
gives a ray solution: c lowers by one or raises by one with one
factor t, so c c is homogeneous. Hence P v lies in the reduction
of the integral ray kernel. For a free image that reduction is
the actual summand fibre by [the ray test](TOP17160.md). It is
rotation stable, so E P v also lifts along this ray at weight 3.
Take the coefficients of orders 0,1,2 in degrees 14,16,18 of
this lift. They form the required u: in each output degree d
take the equation at order (d-12)/2. This uses the unscaled theta
frame at zero. There is no claim of rotational symmetry at fixed
non-null momentum.

## Test for every parameter

In (1) eliminate the 15 degree-14 coordinates of u by substitution.
This gives a linear pencil M = x A + y B with **166 rows and 152
columns**; the last 15 constraints were constant, not multiplied by x.
[Integer construction](rotation4224.rs) and [log](rotation4224.log).
Insert j by ordinary multiplication once, then apply c_i c_j in
that order with j acting first. The parity term here is plus
(-1)^popcount(i AND 10) times wedge by the complement: it uses
the opposite ray parameter to RESONANCE. Changing t to -t only
changes degree rescalings, not P. In both conventions c_a contracts
theta_a, not theta_b. Thus c_a kills theta_b and c_a c_b/h reads
one there, as checked on [384 literal actions](occupation.log)
by [the signed control](occupation.rs).

At 1:1, row operations over the rationals integral at 65521 give
A+B = [I;0] and B = [T;C] in the same new frame. The pivots
are units as checked modulo that prime. Away from 1:1 any kernel
vector is in ker C and is an eigenvector of T at x/(x-y). Thus it
lies in the largest T-invariant subspace V inside ker C. Stacking
C, CT, ... through CT^6 gives modular ranks 14,28,42,56,70,84,89.
Consequently dim V <= 152 - 89 = 63 in characteristic zero.

The following lower dimensions are **rational**, not modular.
In the indicated local parameter s (vary y for x=1, x for y=1 at
infinity), solve M(s) z(s) = 0 modulo s^k, counting the dimension
of the space of truncated vectors over the constant field.

    x:y       k   dimension
    1:8       2       11
    1:20      1        3
    1:32      1       40
    1:56      1        1
    0:1       2        8

For k=2 the actual block has diagonal M(0) twice with M'(0) below
it. Each dimension contributes at least that much to the corresponding
generalized eigenspace in V: use x/(x-y) minus its central value
as local parameter, an invertible change. Then C kills each vector
coefficient, and T minus that eigenvalue sends the last coefficient
to the preceding one, down to zero. The last coefficient determines
the whole solution, including those with zero constant term. This
explains why merely counting eigenvectors would not suffice.

The five distinct contributions sum to **63**, exhausting V. Thus no
other projective parameter can satisfy (1). All five have already
been excluded by the grade-18 integral witnesses in RESONANCE. This
proves nonfreeness for every isolated line, not for a simultaneous
two-dimensional span or a general gauge quotient.

Build the Rust controls with edition 2021, -O and -C overflow-checks=on.

## Separate numerical audit

[Independent reader](audit4224.rs) uses the sum of the first
three weights instead. The required total is 31 in doubled units;
the exterior maximum is 24 and the cubic maximum is 9. Thus theta
is filled on the positive letters, with either no changes or exactly
two flips of single-cost letters (total parity is odd in the cubic).
Rather than pivoting on the original tensor, use the cubic Cartan
highest row at (31,31,31), descending to a basis at grades 9 and 7.
The actual 4224 copies are addressed by these same words. Evaluate
by pushing each input monomial up the word, not descending the
five-index tensor. Exterior order and momentum sign are both reversed.
The substitution in (1) is now applied to inputs before multiplication.

[Log](audit4224.log) checks the same five truncated nullities by
integer elimination on the transpose. As an independent upper check,
use base 1:0 modulo 32003. Reduce the first matrix to [I;0]. The
bottom rows of the second matrix give constant constraints for
y nonzero. Restrict columns to their common kernel, drop now empty
rows, and repeat. Each remaining first matrix is injective. Over
the finite field the dimensions go 152,138,124,110,96,82,68,63.
Equivalently, all maximal minors of the original pencil have a
homogeneous gcd of degree at most 63 there: a constant column change
at each step leaves a bottom block of independent y pivots,
so each maximal minor of the restricted pencil times the matching
power of y is in their span. The point y=0 is not a root. This
bounds the degree in characteristic zero too, by primitive integral
factorization and a surviving nonzero minor. Dropping the raise
entirely fails the base injectivity check. These controls concern
the same mathematical result, not additional exclusions.
