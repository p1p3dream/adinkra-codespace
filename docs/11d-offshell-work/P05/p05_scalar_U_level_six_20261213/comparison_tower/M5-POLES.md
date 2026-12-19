# Harmonic obstruction for transverse central orbits

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract and outcomes

Keep the strong test over rational T and all hypotheses in
[DIRAC-WALL](DIRAC-WALL.md) A. No hypothesis of finite generation
at zero or nonsingular 32-label bracket. Use H for the full
geometric spectral stabilizer and U for one simple fibre with
charges, as in [CENTRAL-PHASE](CENTRAL-PHASE.md) B2. At every
point of [M5-FLATS](M5-FLATS.md) the polynomiality and branching
tests below are necessary. In particular these orbits are excluded:

* Both rank-four tori **when the whole stabilizer is the toral
  preimage** specified in B2, including the disconnected five-axis
  case. In particular this covers rank-four stabilizer torus with
  regular semisimple transverse Z: H lies in its torus, and the only
  nonzero weight pair on the tuple is +/- the primitive relation
  in orthogonal coordinates. A or Z cannot add a multiple of that
  odd-support relation. To see this also for a noncompact choice
  of frame, a regular Z commuting with this rank-four torus belongs
  to its Cartan centralizer, since neither row span contains a root.
* The full SU(5) connected stabilizer on the ten-vector, including
  any finite extension in the normalizer. This excludes the pure
  five-axis volume case even though the toral proof does not apply.

This is not an exclusion of all tori of lower rank or of all
nonabelian stabilizers.

## B1. Polynomiality with arbitrary spectator tests

Let E be the ten-vector. Write Delta for the difference of the D5
half-spinors; |Delta|^2 is the virtual character of the alternating
exterior sum on E, by its product formula. Let h be any fixed
finite virtual B5 character, H_n the n-th B5 harmonic. For **each**
geometric simple the series

    (1+t) integral_H [ chi_U(h') Res(h)(h') |Delta(h')|^2
                       / det_E(1-t h') ] dh'                     (1)

must be a polynomial. Compact Haar is normalized. This is an exact
coefficient test even for disconnected H. Equivalently, form the
alternating sum of graded invariant dimensions in
U tensor Res(h) tensor exterior^j E tensor Sym(E), with the sign
(-1)^j, and multiply by 1+t. Thus uncanceled poles, not just a
zero weight, can disprove a proposed stabilizer and fibre.

Proof: the generating series for Res H_n is (1+t)/det_E(1-t h').
Frobenius reciprocity gives the coefficient as the pairing against
the induced section character. It is identical on all conjugate
simple factors: it is an integer multiplicity difference, the test
representations are unchanged under the possible D5 diagram flip,
and base change preserves dimensions of intertwiner spaces. Geometric
simplicity is not assumed; use the finite-orbit descent of
CENTRAL-PHASE B2. Summing therefore multiplies by a positive integer.
But X=Res V-C. The fixed tensor h times V still has admissible
restriction; only finitely many H_n can occur there since each
contains the trivial D-type. The disjoint endpoint formula applied
to Delta Res H_n and Delta Res(h V) gives twice this multiplicity.
The finite correction also stops since the endpoints grow.
This proves polynomiality, not positivity for arbitrary virtual h.

More generally after tensoring by any fixed honest B5 character
the multiplicities in X, away from a finite error, must be a
nonnegative sum of whole interlacing boxes. This second test will
be used in B4.

## B2. Odd-prime pole

Use plane variables x_i on the orthogonal torus and set
y_i=x_i+x_i^(-1). Suppose H is the full inverse image in Spin of

    product_(1<=i<=k) x_i = 1,       k=3 or 5.

Sign choices can be aligned by an ambient signed permutation for
this test. The relation is primitive in the SO lattice, but for
k=5 divisible by two in the Spin lattice. In particular one cannot
drop the second component. Use only h polynomial symmetric in y;
these are virtual tensor characters (elementary symmetric functions
follow successively from exterior powers). All other factors in
(1) apart from U factor through SO. Thus only the spin-centre-even
part U_+ contributes. Its character is a Laurent polynomial on the
indicated SO kernel, with integer lifts of weights unique modulo
the relation.

Why dim U_+ is a positive power of two, including 1: the bracket
has positive rank because its vector projection is p. Its radical
annihilates a simple by nilpotence. The identity torus splits
the active labels into nonzero opposite weight pairs and a trivial
weight block. For k=3 the full inverse image is connected, with no
zero spin weight. For k=5 it is the identity torus times the order
two spin centre (the centre maps to -1 under the half-relation).
On paired weights use honest exterior creation and contraction;
the connected torus acts trivially on the remaining zero-weight
labels, and after the exterior factor its multiplicity has a
single torus character by simplicity. The spin centre acts as the
grading up to overall sign, since it anticommutes with all letters.
Equivalently adjoin this involution to the active Clifford algebra
as one additional nondegenerate generator. Its complex simple
dimension is a power of two. If parity is separately imposed, its
product with the spin centre is a commuting even involution, hence
scalar. An invertible active charge exchanges the central halves.

Take a primitive k-th root z. For an integer lift of a monomial
of chi_(U_+) Res(h), constant term on H sums the five-axis
constant terms over all translates by j times the relation,
j in the integers. Against (2-y)/(1-t y+t^2), exponent m gives

    q_m(t)/(1+t),   q_0=2,   q_m=-t^(|m|-1)(1-t) otherwise.

For large positive or negative j the first k numerators multiply
to (-(1-t))^k t^(k |j|-k +/- sum_(i<=k) m_i).
Thus after multiplying the series by 1-t^k and setting t=z,
only the two tails survive. Up to a common **nonzero** factor,
evaluate the first k variables all at z and all at z^(-1), add,
and use the remaining single-axis functionals at z. There is no
branch or lift ambiguity because z^k=1. No contour integral at a
pole is required.

For k=5 take h=1. The evaluation sum is congruent to 2 dim U_+
modulo (1-z) in the cyclotomic integers, nonzero since k is an
odd prime and the dimension is a power of two. This contradicts (1).

## B3. Clearing the two spectators for k=3

Here the first three y's all equal -1 at either evaluation. Take

    h = elementary_2(y_1+1,...,y_5+1) times f(y_1,...,y_5)

with f symmetric. Only (y_4+1)(y_5+1) remains in the first factor.
Since 1-z y+z^2=-z(y+1), these two factors clear the spectator
denominators exactly. This identity holds for the rational
constant-term functional by multiplying before specialization.
Functions f specialize onto all symmetric polynomials in the two
remaining y's by recursively extracting their elementary functions.

Average the sum of the two evaluations of chi_(U_+) under inversion
and interchange of the two spectators. The result is a symmetric
polynomial in y_4,y_5, nonzero since at x_4=x_5=1 the same odd-prime
congruence applies. It is real on the compact torus (conjugation
inverts all five coordinates). It can be detected by some symmetric f
against the weight (2-y_4)(2-y_5), positive almost everywhere:
choose its own polynomial in the complex span of tests and integrate
its square. By linearity some virtual integral test works. This is
again a genuine pole. A larger H has another integration measure;
one cannot simply restrict it to its torus and ignore that measure.

## B4. A distinct obstruction for SU(5)

Suppose H has connected image SU(5), acting on E as U5 plus U5*
in complex notation. Take a fixed finite B5 tensor factor whose
restriction contains the dual of the fibre, so that the enlarged
induction contains scalar functions on D/H. Such a factor exists
by compact induction and B5 to D5 interlacing. This is only a
character test. It does not assert that the enlarged field is simple.

On three copies of E the complexified SU(5)-invariant polynomials
are generated by the nine pairings of the three vectors with
the three covectors. One elementary proof: on the dense open
where the pairing matrix is invertible split by their span and
the common kernel. Move to the standard vectors and the given
matrix on their span, adjusting the determinant in the two unused
directions. Evaluation there is polynomial in the matrix entries.
On mutually orthogonal isotropic triples the matrix is skew.
Consequently a D type (a,b,c,0,0) with SU(5) invariants must
have a=b and c=0. Indeed the coordinate ring of the triples contains
that D type paired with the GL(3) highest weight (a,b,c): multiply
the first 1,2,3 flag minors to powers a-b,b-c,c. The resulting
joint highest vector survives on an isotropic frame, and the
commuting groups act semisimply in each degree. Invariants lift by
averaging. Polynomials in one skew three-by-three matrix have
only shapes (j,j,0), by exterior-square of the three-space being
its dual times determinant. Only integral weights are needed.

In any induction with fixed finite fibre, for integral labels
(a,b,c,0,0) the first two coordinates must differ by a bounded
amount and the third must be bounded. In fact for any fixed
SU(5) type, its covariants on triples form a finite module over the
pairing invariants. To see finite generation, the module they
generate inside the polynomial ring tensored with the fixed
coefficient space has finitely many invariant generators by
Noetherianity; average scalar coefficients to express every
invariant in them. The same argument works on the isotropic
quotient. Close the generators under GL(3) in their finite degrees.
Tensoring a (j,j,0) with one of those bounded polynomial shapes
adds only boundedly many boxes. This proves both bounds directly.

The line of invariant complex structures J in exterior-square E
is preserved up to sign by the normalizer of SU(5). Hence scalar
functions on D/H contain all (n,n,0,0,0) for positive even n:
choose a highest two-form coefficient nonzero somewhere on the
orbit of J, and take even powers. It is nonzero since exterior-square
E is simple and J nonzero. For large n any B5 box supplying this
D type has a_2=n, a_3=i between zero and n, a_4=a_5=0. It also
supplies (n,i,0,0,0) and (n,n,i,0,0). The former needs n-i
bounded and the latter i bounded, impossible. The covariant bound
just proved applies to **all** integral three-row labels, including
(n,i,0,0,0), and to every conjugate orbit. Finite error is harmless.

For the pure rank-four five-axis form the only allowed terms are
the two opposite volume wedges on a pair of dual five-spaces.
Both coefficients are nonzero for a closed nonzero orbit (a lone
wedge contracts to zero). The connected stabilizer has Lie algebra
sl(5): off-diagonal skew blocks send the volumes into distinct
mixed wedge sectors injectively, and the trace acts nontrivially.
So B4 applies.

## C. Checks

Sol supplied the prime-five tail idea in 01a275ca-20ad-75d2-9a85-6fb979f6ac3e
and checked the full-preimage correction and cube spectator refinement
in 01a275cc-35a0-7211-ae0b-a87795f46f8c. [ten_m5pole.rs](ten_m5pole.rs)
checks the one-axis denominator recurrence through absolute exponent 32,
the two odd-prime dimension controls, and the zero-tolerance
interlacing pattern for n=1 through 100. [Output](ten_m5pole.log).
The arbitrary-exponent identity and the bounded-tolerance proof in
B4, not that finite control, give the exclusions.
