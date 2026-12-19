# The regular visibility criterion: incompatible with the saturated test

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Precise test

Work in the finite linear polynomial problem over rational T = Q[p_0,...,p_10],
with the usual rational Spin(1,10) data (split constants for characters),
m = (p), and the 32 supercharges with the translation bracket. Genuine
gauge is quotiented **before** equations. Let L be the resulting finite
T-module, assumed algebraically covariant, nonzero in generic rank,
with strict brackets on L. No free or graded lattice is assumed.
Take regular covariant equations D:L -> Y into a finite module,
charge-compatible with the appropriate parity convention. Require the
ordinary 256 null kernel off the vertex (44 + 84 | 128, ordinary little
group), and no other nonzero-momentum solutions. A first-normal
condition can be added without changing the obstruction. Set

    H = ker(D mod m) in L₀ = L/mL,
    K = intersection of kernels on L₀ of all T-linear rows L -> T
        regular at m.

Localization at m is allowed: clearing a unit denominator does not
change a row kernel at zero. Saturation means torsion-free quotient;
the rank test forbids invariant saturated submodules of strictly
intermediate generic rank. We test the following strengthening:

1. L is torsion-free. At the local ring of zero there is no nonzero
   proper direct summand split by a charge and Spin equivariant
   idempotent. One can strengthen this to the completion as well.
2. There is no field submodule supported just at the vertex. In
   particular restriction of sections to the puncture is injective.
   This already follows from torsion-freeness. It does **not** say
   every intrinsic solution at zero lifts to a family of solutions.
3. **Regular component visibility.** A direct formulation requires
   that the rows separate L₀ (K = 0). For the ordinary-vertex
   problem even the following weaker test suffices: H has the
   ordinary 583 character and regular gauge-invariant component
   equations detect non-solutions at zero. Precisely, a collection
   of regular scalar rows on L has common zero space H there. This
   includes applying component observations to D if those detect
   its intrinsic zero test. Equivalently for this linear question
   K is contained in H: the span of the evaluated rows is the
   annihilator of K, so a finite subset of linear combinations
   suffices. Requiring the rows themselves to factor through D is
   stronger and also covered.

**Decision: no such model passes the saturated intermediate-rank
test over rational T.** This is a universal exclusion for this
criterion, not a classification of all singular targets. In fact
it suffices that dim K < 935, or that K has no doubled height
at least 7. Neither the wave condition nor indecomposability is
needed in this implication. A model with an ordinary 583 at zero
and a huge invisible space *outside* the kernel fails condition 3.
The bare requirement that a few physical classes be observable
is not condition 3.

## B. Proof and variants

Apply [the visibility lemma and the top-two-height proof](INVISIBLE117.md)
to L. To spell out why it is independent of equation presentation:
a minimal free cover over the local completion has closed generator
space L₀. Rows with a unit minor on a complement of K put every
relation on a graph over K, also on a generic non-null line. Thus
if K has no high weights, the high generator slices agree with
the non-null character and the first-order bracket defects there
are zero. The linear parts of relations have values in K since
relations have no constant part and the chosen scalar rows kill them.

Write the geometric non-null character as U times X, with U the
65536 charge simple, n the maximum doubled first coordinate of X.
If X has just one central parity it lacks height n-1. At height
n+8 the generator slice is T₀ nonzero; the next has dimension
16 dim T₀. Here n+7 >= 7. The lowering and raising maps between
these slices satisfy RL = 0 (here L denotes the lowering map only).
Differentiating the mixed bracket in nine transverse directions
puts every gamma image of ker L in im R. Their dimensions force
equality; the even nine-dimensional Clifford action forces ker L
to be the whole spinor factor times a subspace of T₀. A unit
lowering label acts injectively on T₀ by the longitudinal square,
so ker L = 0. Then R = 0 contradicts the raising square.
The transverse and longitudinal signs and heights are those of
[TRANSVERSE-JET](../compensator/TRANSVERSE-JET.md).
The dimension version uses the B5 minimum 935 in INVISIBLE117.
For the ordinary character the maximum doubled height is only four.

It follows that **both** central parities occur in X. With z the
central spin involution, w the antisymmetrized product of the 32
charges, the two submodules are

    ker(z w - a (p²)^8),    ker(z w + a (p²)^8).

The rational square constant a is justified by the Pfaffian and
slash determinant in [TWO-KERNELS](TWO-KERNELS.md), not by making
a quadratic extension of T. Each operator commutes with every
charge and Spin; on the generic fibre its zero space is one
multiplicity parity. The quotient embeds in L by the operator,
so torsion-freeness makes each kernel saturated. Both ranks are
strictly intermediate. They need not be complementary locally.
In particular indecomposability does not defeat this argument.

### If continuation is meant literally for solutions

Here is a separate implication for a different possible reading.
Suppose the ordinary zero classes themselves must lie in the span
of limits of punctured **solution** vectors in regular components,
and be separated by such components. More precisely, choose a finite
equivariant regular component map b:L -> T tensor E that is
injective on H at zero, and require b₀(H) to lie in the span of
finite limits of b_p applied to waves for p approaching zero along
the punctured cone. Algebraically one may use extensions over
arcs, or projection of the Zariski closure of the wave images.
The obstruction below works for each such b, including a stack
of rows together with their Spin translates. For polynomial
rows the translates span a finite space by finite generation and
rational equivariance.

This variant is impossible even **without** the rank test.
At a nonzero null vector the map from its wave to each constant
Spin(11) summand E_λ is equivariant for its vector stabilizer.
Null translations act trivially on the wave, so the image lies in
the null-translation invariants. Those have Spin(9) label the tail
(λ₂,...,λ₅), by the Levi highest-vector argument in
[INTRINSIC98](INTRINSIC98.md), now applied to invariants instead
of coinvariants. Allowed tails in doubled coordinates are
4000, 2220, 3111. The ordinary types 1, 65, 165, 32 and 320 have
tails 0000, 0000, 2200, 1111 and 1111. Thus every wave image
has zero projection onto the ordinary isotypes of E, a fixed
linear condition inherited by all limits and their span. But
b₀(H) is itself in those isotypes. This contradicts injectivity.
This test on solution limits is *not* silently inferred from the
absence of point-supported field sections.

If one asks only for K intersect H = 0, without any solution
continuation or component detection of non-solutions, neither
argument replaces that hypothesis by K contained in H. In
particular the equation-side and redundancy alternatives of
INTRINSIC98 must not be called classified by this proof.

## C. Controls

The original [visibility review](review-invisible117.md) and
[parity review](review-actual117-checks.md) cover the two main
inputs. The five labels come from the [ordinary comparator](../../p05_117_origin_ordinary_comparator_20261209/README.md).
The new integer reader in [the 120 check](EXACT120.md) checks the
five tail exclusions directly. The point summand of WAVE120
violates conditions 1 and 2; the non-point construction alone
has zero intrinsic kernel and fails visibility. Neither is a
counterexample to this strengthened theorem.
