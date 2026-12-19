# Root directions and three pole calculations

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Scope

Use [M5-LOCAL](M5-LOCAL.md) A throughout. L numbers are lines
of [ten_m5flat.log](ten_m5flat.log), not orbit numbers. These
tests work on each geometric simple. In particular they do not
exclude a rational descent by assuming geometric simplicity.

## B1. Which roots can interfere?

Take the signed permutations with an even number of sign changes
preserving Lie S and retain their distinct restrictions. An actual
root reflection of Hbar must occur here by the normalizer in
[M5-FLATS](M5-FLATS.md). It must differ from identity by rank
one. Its root alpha must restrict from a ten-space orthogonal root
(+/-e_i +/-e_j), be nonzero, and be negated by the reflection.
For each candidate normalize the reflected direction h by
alpha(h)=2. Its entries are integers. In the ten-vector every
weight v with v(h)>0 lowers injectively to v-alpha, by the
sl2 string decomposition. Test multiplicities **on all of S**.
These necessary tests overcount rather than miss possible roots.

[Strings](ten_m5strings.log) gives every surviving absolute coroot
pattern (sorted). [Axes](ten_m5axes.log) gives the primitive direction
and the rational subspace fixed by its reflection, the image of
v -> 2v-alpha(v)h. This is the centre for a single root direction;
for more roots intersect such spaces. On L24 the only pattern
01113 is impossible: the maximal sl2 weight three has multiplicity
one. Its simple string has alternating invariant form, so an
orthogonal ten-vector needs even multiplicity. No assumption on
other commuting symmetries is needed.

## B2. Free axes and the component checks

Use [ten_m5freeaxis.log](ten_m5freeaxis.log). A successful entry
requires all matching planes to vanish on the indicated coroot
direction, not the converse. Zero residues in the profile must
be movable along the kernel of the matching coordinates. The good
points must lie in the reflection and inverse orbit. For each
tier 4 entry the only possible direction is the one displayed,
with entries 0,+1,-1. Thus M5-LOCAL B4 applies if it occurs;
if not use the separate torus test. Where strings allow 00022
as well as 00011 on the same primitive line, both give the same
reflection and the same free direction. Further cases:

* L4: the order-three profile has first three matching planes,
  with the last two zero and freely movable. Both possible
  directions are free and the point is central, also if both
  occur. Indeed it annihilates the derived directions in the
  angle metric, hence is fixed by every root reflection and has
  odd order. L8 and L11: apply the tier 3 entry only if the
  **only** direction is (0,0,0,1,-1).
* L12: use N=9, m=(4,-3,4,4,3), l=3. All three possible root
  reflections permute planes 1,3,4. The matched planes 2 and 5
  are free of every such root, and m is central. The ambient
  action group of order six is exactly these permutations.
  If the Weyl group is nontrivial it is a transposition group
  or all of S3. In the former case its normalizer has order
  two, in the latter the quotient by the Weyl group is trivial.
  Thus the component group is prime to three: the remaining
  centralizer kernel is covered by the index-one check of
  M5-LOCAL B2. This justifies use of the tier 2 entry. For
  trivial Weyl group use the different order-seven torus test.
* L14: suppose there is no root on the last three planes.
  Their angles sum to zero, and the first two are opposite.
  Use N=9 and the torus-reader profile (4,-4,-3,-3,-3), l=3.
  In S it selects the four independent sign choices for the
  two blocks, since the first two absolute residues must agree
  and only the displayed assignment permits the triple sum.
  The triple is a positive triangle and the first two planes
  are free. There is no other component at this profile.
  Indeed any element of order nine can be conjugated by the
  identity component to normalize S here: it preserves the
  connected centre and, on a possible single derived A1,
  its automorphism is inner, so it preserves some maximal
  circle there. Its action of odd order fixes the first
  repeated-frequency direction and on the last three is
  identity or a three-cycle (the triangle permits permutations
  and simultaneous negation). In the latter case the rotated
  three complex lines have eigenvalues differing by cube roots
  of unity. These are either all primitive ninth roots or include
  one, neither allowed. In the former case use simultaneous
  diagonalization and the index set {1,2}.
  
  Along the contributing sheet sum the four traces as a function
  of the free first angle. The transverse constants agree, as
  do Weyl density (if present, on the first block only) and all
  remaining factors at any fixed profile. The sum is not identically
  zero: specialize the free angle to zero, leaving the central
  cube element w on the last three planes or its inverse. Every
  component, after normalizing S by inner conjugation, sends w
  to w or its inverse. Thus every connected type in M5-LOCAL
  B4 has the **same inverse trace sum** there. Retain only one
  type before the congruence, dividing also by residual dimension
  and multiplicity. This gives twice a power of two modulo three.
  Therefore some arbitrarily nearby generic free angle at the
  original ninth-root profile gives a nonzero coefficient. This
  covers torus identity component or just the first-block A1,
  not roots in the triple.

## B3. Two coincident doublets: L33 and L46

After the torus test the only possible root has primitive
direction with four nonzero entries. The string test gives four
doublets and two trivial lines. In the all-matching order-three
(L33) or order-five (L46) profile there are just two inverse
points, by [ten_m5local.log](ten_m5local.log). They are central.
Orient the planes toward the matched phase. The centre speeds
in [ten_m5axes.log](ten_m5axes.log) become four copies of 1 and
one of -d, d=2 or 4, respectively. The four active plane signs
on the coroot are two plus, two minus. In particular it would be
wrong to apply the torus pole unchanged: Weyl density vanishes.

Write rho=1-epsilon. Near a selected point use the product cover
of the centre (angular displacement v) and SU(2), with eigenangle
u near zero on SU(2). The four matching doublet factors give

    1 / ((1-z exp(iu))(1-z exp(-iu)))^2,   z=rho exp(iv).

Against smooth SU(2) class amplitude A, this integrates to
B(z)/(1-z^2), where B is smooth up to the closed disk and
B(1)=A(1). Indeed expand the kernel as
sum_(j>=0) (j+1) chi_j(u) z^j / (1-z^2) by differentiating
z/(1-2z cos u+z^2), then use rapid coefficient decay. The same
holds uniformly for smooth parameters v,rho, taking a local
cutoff and extending by zero. All nonmatching factors are smooth;
take the bump to be one at the chosen profile. Thus one is left
with the two circle denominators

    (1-rho^2 exp(2iv)) (1-rho exp(-idv)).

Multiplication by epsilon and v=epsilon s now give an integrable
limit with factor integral ds / (2(1-is)(1+ids)), strictly positive
by opposite signs. The inverse point has identical factor. The
remaining central trace sum is nonzero by M5-LOCAL B4. This
eliminates both rows without an absolute-integrability assumption
on a quadratic Weyl numerator in two scaled variables.

## B4. A residual dimension test and a double pole

For L53 and L55 with their single possible A1, the residual
A1 dimension after the Clifford implementer is removed must
be divisible by seven. For L8 with just (1,-1,0,-1,-1) it
must be divisible by five. For L61 five is necessary but
**still impossible**. See [ten_m5residual.log](ten_m5residual.log).
The points form one actual reflection and inverse orbit on the
positive set, r=k, and the selected element is regular in A1:
its reflection changes it modulo the indicated prime. Thus
Weyl density is nonzero. At a noncentral point divide out just
component multiplicity in M5-LOCAL B4. Reduction gives a nonzero
sum if the residual dimension is prime to p. This proves the
divisibility tests. All claims here use the index and automorphism
checks at the same prime.

On L61 put h=(1,-1,-1,-1,0), z=(0,0,1,-1,2). They are coroot
and centre directions. At m=(1,-1,2,1,1)=h+3z mod 5, l=1,
all four profile points are related by reflection and inversion.
In the two angles along h,z, write x,y for the exponentials of
the displacements. The matching inverse denominator is exactly

    (1-rho x)^(-2) (1-rho/(xy))^(-1) (1-rho y^2)^(-1).

Suppose the residual dimension D is divisible by five. In the
connected product cover the residual SU(2) character
sin(D u)/sin(u) has a simple zero at u=2 pi/5. It factors from
the entire c-even trace, since all connected types have this
dimension and SU(2) type. More explicitly lift the two one-parameter
groups to the universal cover, using the canonical Clifford
implementer there. The residual centre acts by a scalar on each
type. At m use the lift at (2 pi/5,6 pi/5), whose fifth power in
Spin is 1 or c. Since the residual SU(2) matrix has fifth power
one, the remaining block operator on c-even vectors has fifth
power one. Hence after factoring out chi_(D-1) and common
multiplicity, the remaining trace plus its conjugate is nonzero
by the same congruence, with no factor D. The paired trace
therefore vanishes simply, with only its h derivative nonzero.
The Weyl density is nonzero. Pull the four local patches back to
one via Weyl and inversion (the full plane determinant is invariant);
the remaining smooth amplitude A has this same simple-zero property
times a common nonzero factor. It vanishes at the centre of the
patch for **every** rho.

For a Fourier monomial x^i y^j the normalized torus integral
of the displayed inverse denominator times this monomial is

    sum_(s>=s0) (2s+j-i+1) rho^(5s+2j-i),
    s0=max(0,ceil(-j/2),ceil((i-j)/2)).

Indeed the three expansion indices are 2s+j-i, 2s+j and s.
After subtracting the constant-monomial answer, multiplying by
epsilon and taking the limit the result is (j-3i)/25:
the shifted initial index changes only finitely many terms, and
the two singular terms are (j-i)/5 and -2(2j-i)/25.
This limit can be summed against the smooth amplitude. To see
uniform polynomial bounds put M=1+|i|+|j|. Below s0 bound the
subtracted initial sum by O(M^2); in the common tail the shift
of exponents costs at most |2j-i| epsilon times rho to the
smaller exponent, at most |2j-i| epsilon rho^(5(s-s0)).
Together with the shifted linear coefficient this gives a uniform
polynomial bound after multiplication by epsilon. Fourier coefficients
decay rapidly uniformly up to rho=1. The constant subtraction costs
nothing by A(1,1)=0. The surviving functional is proportional to
the z derivative minus three times the h derivative, nonzero here.
This contradicts boundedness and excludes L61.

## C. Checks

The [ledger](M5-LEDGER.md) identifies the reader output columns.
The free-axis argument uses Sol's split SU(2) observation
01a275e7-96c3-7882-a7fa-2bd4a672aef5 and the local-profile correction
01a275ef-0d88-72e3-82a2-7d2b36eb7ff1. The doublet and derivative
arguments here are additional, not covered by that hand review.
