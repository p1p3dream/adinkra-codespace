# A unique possible torus twist at full bracket rank

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Statement

In [CENTRAL-PHASE](CENTRAL-PHASE.md) assume H **is** a maximal
torus of Spin(10), the 32-label bracket is generically nonsingular,
and either direct visibility K=0 or K is contained in the ordinary
583 (symmetric metric, three-form, vector-spinor) at zero. Use the
strong generic joint-subspace test over rational T. Normalize the
exterior simple using one whole half-spin polarization. Then the
only possible multiplicity twist, up to signed permutations, is

    mu = (1,1,1,1,1)    in DOUBLED orthogonal coordinates.

This is a necessary condition. [PAIRED-ORBIT](PAIRED-ORBIT.md) gives
a rational generic realization, not a visible lattice with a wave.
The argument need not apply to a smaller stabilizer, a degenerate
bracket, arbitrary large K, or the smaller-cardinal test.

## B1. Endpoint extraction

Use ordinary coordinates for characters, and doubled for mu and
subset sums w. The exterior character F is the product of (1+x^(l/2))
for all sixteen l with entries +/-1 and evenly many minus signs.
Changing to the other half replaces l by -l, leaving F unchanged
since their sum is zero. Hence F is invariant under all signed
permutations. The torus multiplicity is a line and CENTRAL-PHASE
forces its weight mu/2 to be spinorial, so all entries of mu are
odd. By rational simplicity, geometric simple factors are conjugate.
Comparing their tori in D changes weights by signed permutations
(the D5 diagram change is included). Changing polarization carries
no extra determinant twist. Thus **all** contribute equally to
signed-permutation invariant tests. Take mu decreasing and positive.

Write H_n for the B5 traceless symmetric tensor with first coordinate
n (ordinary units). Let Delta be the D5 half-spin difference and
put

    p_n = CT [ |Delta|^2 Res(H_n) F x^(mu/2) ].

By Frobenius reciprocity for the compact torus this is the pairing
of Delta Res H_n with Delta times one induced factor. Inverting
weights gives the same answer. Since X=Res V-C by DIRAC-WALL B2
and endpoint pairs are orthogonal of norm squared two by B3,

    mult_V(H_n) = (s/2) p_n + <Delta Res H_n, Delta C>/2,       (1)

where s is the number of geometric factors counted with multiplicity,
at least two. Here C is an actual finite subcharacter of Res K.

With the ordinary error budget the last term is **zero for n>2**
and at most **one for n=2**. Indeed the two endpoints have first
coordinate n+1/2. Every weight of Res K has first coordinate at
most 2. At 2 only the traceless transverse metric 54 can contribute,
once: its top slice is a single weight (2,0,0,0,0). To reach
each endpoint at n=2 requires exactly this weight and the matching
spin weight, giving at most one in absolute value per endpoint.
This uses the small invisible character, not just its dimension.

## B2. Exhaustion of the twists

The harmonic series on the torus is

    sum Res(H_n) t^n = (1+t) / product_i ((1-t x_i)(1-t/x_i)).

Use |Delta|^2 = product_i (2-x_i-x_i^(-1)). Only odd subsets of
the sixteen letters contribute. For an odd subset sum w put
h_i=|mu_i+w_i|/2. A single-axis geometric series gives numerator
2 if h_i=0 or -t^(h_i-1)(1-t) otherwise, over 1+t in both cases.
Thus P=sum p_n t^n has denominator (1+t)^4 and numerator the sum
of products of those five numerators. Under the hypotheses P is
a polynomial: every H_n contains the trivial D type on restriction,
so only finitely many occur in V by admissibility, and the finite
correction in (1) stops. This argument suffices even without proving
divisibility for free-standing test characters.

For every odd subset, |w_i|<=7. Also sum |w_i|<=15: maximize
against a vector of five signs, taking all letters with positive
dot product. Against all plus these are the all-plus and the ten
two-minus letters, giving 5+10=15. Other sign tests permute or
negate the list, with the same positive sum since the total is
zero. The all-plus maximizer is unique, odd and has w=(3,3,3,3,3).
Thus the numerator has degree (sum mu_i+15)/2 and leading
coefficient 1; equality in the triangle inequality with positive
mu forces the all-plus test.

If mu_1>=15, each summand has h_1>=4. So P begins no earlier than
degree 3 and P(1)=0, whereas its top coefficient is one. This is
impossible by (1). For K=0 even mu_1>=9 suffices, since h_1>=1
and no low coefficient may be negative.

For the remaining 462 multisets of five positive odds through 13,
exact division leaves just two with no negative coefficient above
degree two:

    11111   2 12 50 85 85 41 1
    31111   0  6 -3 12 27 45 40 1

The second fails (1) at n=2 even for the ordinary error budget.
For the minimal twist under direct visibility the first row times
s/2 is therefore the **entire** sequence of one-row multiplicities.

## C. Reproduction and limits

[ten_twistwall.rs](ten_twistwall.rs) checks the 56 direct-visibility
small cases ([log](ten_twistwall.log)). [ten_twisterror.rs](ten_twisterror.rs)
checks 462 using coefficient arrays of exact numerator degree plus
one, with zero remainder, leading and t=1 checks
([complete output](ten_twisterror.verified)). The initial fixed
buffer omitted index 40 at the final degree; ten_twisterror.log
is partial and is **not** a certificate. The complete output is
the one ending with the 462 assertion.

[ten_torusrows.rs](ten_torusrows.rs) separately multiplies the
exterior weights by all five finite difference factors and uses
Freudenthal recursion for B5 weights, checking each character's
dimension by Weyl's product. At the minimal twist all 252 labels
through doubled first coordinate 9 give nonnegative values, and
the integral one-row prefix agrees ([log](ten_torusrows.log)).
This bounded check is neither an all-label proof nor a test of
the kernel of multiplication by Delta. No existence conclusion
is drawn from its passing.
