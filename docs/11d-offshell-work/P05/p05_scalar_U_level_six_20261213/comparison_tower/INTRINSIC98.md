# Which zero-momentum classes cannot come from the wave? 14 December 2026

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract

This is a new constraint on the open case of [FOLLOWUP117](FOLLOWUP117.md),
not an identification of an intrinsic kernel with component equations.
Use T = k[p_0,...,p_10] in characteristic zero, m = (p), r = p²,
and the genuine field quotient L. Take a finite regular T-linear
Spin(11)-equivariant equation D:L -> Y. We ask about its *own* fibre

    H = ker(L/mL -> Y/mY).

Allow nonfree terms and any finite gauge jump. Assume rational algebraic
group actions, with the usual finite-type equivariant modules, so the
underlying group modules are locally finite. One can extend constants
for all the tests. No grading of D by momentum degree, no comparison
through the selected pair, and no reciprocal kinetic are required.

Take D generically injective, injective on fibres off the cone, with
L,Y locally free off zero. Require a 256-dimensional ordinary null
kernel on the punctured cone, compatible with all charges there.
In particular the active Clifford algebra is nondegenerate on 16
letters, the radical has 16 letters, and D intertwines the actions
(with a parity shift if needed). We use only the ungraded Spin character.
The following weaker direct hypothesis suffices instead of the punctured
conditions: A = ker D is supported at zero; for C = coker D, its torsion
B is supported on the cone and (B/rB) off zero is an ordinary wave
bundle, or a quotient of one. Torsion here is over T, not over T/(r).
Write J = H⁰_m(C) and Z = C/B. A and J have finite length.

**Result.** If D is generically bijective and A = J = 0, H cannot
contain **any** of the scalar, traceless metric 65 or spinor 32.
In particular it cannot have the ordinary character, regardless of
the rational saturated test. The conclusion applies to reflexive L
and torsion-free Y of equal rank under the stated punctured conditions.
For a general D, an ordinary H requires

    1 + 65 + 32  contained as Spin types in
    A/mA  ⊕  (V ⊗ J)  ⊕  Tor₁^T(Z,k),             V = 11.

Thus a square generic model needs length(A) + length(J) >= 43.
If the fields are torsion-free then A = 0, and in this square case
J must contain V and at least one of 32 or 320. If there is no
point defect but redundant equations give positive generic cokernel
rank, then Tor₁(Z,k) must contain all 98 dimensions. These are
necessary bounds, not sufficient conditions or an existence claim.
The gauge-only price d >= 210 of [GAUGE-JUMP](GAUGE-JUMP.md) still
applies to a positive-rank model passing the saturated test over rational T.

## B. Proof and upstream trace

**1. Why the torsion layers see only the wave.** On the puncture the
kernel as a module is zero by generic injectivity and local freeness.
At the generic cone DVR, Smith form therefore has exactly 256 positive
elementary exponents. The torsion B has reduced fibre of dimension
256 there. The punctured reduced cone is one geometric Spin orbit;
every coherent equivariant layer r^i B / r^(i+1) B on it is a bundle
(generic freeness and transitivity). The same holds for C/rC and
Z/rZ. In 0 -> B -> C -> Z -> 0 the first map stays injective modulo
r since Z has no r-torsion. All objects inherit the charge action.

At a nonzero null point, this reduced 256 of B is one simple active
Clifford module. The radical letters act by zero: their ideal is
nilpotent by exterior degree, so cannot act onto a simple active
module. Null translations fix the active action modulo the radical
and hence act by scalars, necessarily trivially as a unipotent group.
The Spin(9) action is the ordinary one: compare to the prescribed
256 kernel, since the active matrix module is unique and Spin(9)
has no character with which to twist the implementers. This gives
44 + 84 + 128. Multiplication by the invariant r^i surjects from
the reduced bundle onto each subsequent layer. No assumption of a
simple first normal or of a reduced cokernel is needed. This argument
is for an equation map with the indicated equivariance, not for an
arbitrary matrix selected on a single ray.

**2. Restriction on sections.** Use the [null stabilizer and section
calculation](../../p05_117_reflexive_wave_vertex_20261208.md).
B/J injects into its restriction sections off the origin, since
the kernel consists exactly of elements supported at zero. Filter
there by powers of r, which terminate since B is finite and supported
on r = 0. If a finite simple G = Spin(11) type maps into these
sections, use the first nonzero layer of its image. Taking sections
need only be left exact. Evaluation at a fixed nonzero null vector
is then a nonzero stabilizer map: otherwise by transitivity every
value in the reduced layer is zero. For the scalar exclusion alone,
V restricted to Spin(9) is 1 + 1 + 9 and so has no such map.

In general the stabilizer is Spin(9) times its normal null translations
(semidirect product). The latter act trivially on the layer, so
evaluation factors through their coinvariants. For highest weight
λ in ordinary orthogonal coordinates these have Spin(9) highest
weight (λ₂,λ₃,λ₄,λ₅): dually the nilradical invariants are precisely
the Levi module generated by the highest vector, since any further
Levi highest vector there would be another G highest vector. Both
odd orthogonal types are self-dual. Thus the only possible tails are

    (2,0,0,0), (1,1,1,0), (3/2,1/2,1/2,1/2).

This tests *all* sections, not only minimal generators of a particular
extension. In particular there is no reliance on a selected-column rank.

**3. Passage to H.** Factor D through I = im D. Right exactness gives

    A/mA -> H -> ker(I/mI -> Y/mY) -> 0,
    Tor₁(C,k) -> ker(I/mI -> Y/mY) -> 0.

The second line means a surjection by the Tor sequence, not an
isomorphism. Filter C using J inside B inside C. Long exact sequences
bound the simple types of its Tor₁ by the sum for J, B/J and Z.
The Koszul complex on the eleven momentum coordinates makes Tor₁(N,k)
a subquotient of V ⊗ N. Spin types can be counted through these
subquotients by characteristic-zero reductivity. For each ordinary
type the V-tensor test on B/J is as follows; labels in the table
are dimensions, checked by highest weights.

| type sought | types in V times that type | allowed by wave tails |
|---|---|---|
| 1 | 11 | none |
| 65 | 11, 429, 275 | none |
| 32 | 32, 320 | none |
| 165 | 55, 330, 1430 | 330 |
| 320 | 32, 320, 1408, 1760 | 1408 |

The [ordinary zero classes](../../p05_117_origin_ordinary_comparator_20261209/README.md)
are 1 + 65 + 165 and 32 + 320. The last two rows of the table
are only possible sources, not proofs of survival. Without Z the
least possible price for 1 and 65 together is 11 (a single V in J);
using A alone costs 66. The spinorial price is separately at least
32. When A = 0, J = 0 but Z is present, replacing Y by the inverse
image of B in Y removes these 98 possible classes: the resulting
equation has cokernel B. The replacement need not preserve the
intrinsic vertex kernel, which is exactly the issue.

Finally, reflexive L has depth >= 2 at m, and torsion-free Y depth
>= 1. Then A = 0 and the sequence 0 -> L -> Y -> C -> 0 gives
H⁰_m(C) = 0. Torsion-free equivariant terms are locally free off
zero here: the nonfree locus has codimension at least two by DVR
freeness, whereas every nonzero geometric orbit has codimension one.
No inference of freeness at zero is made.

## C. Reproduction

[ten_intrinsic98.rs](ten_intrinsic98.rs) multiplies each B5 Weyl
numerator by the vector character (zero and ten signed weights),
drops singular terms, sorts with sign, and tests the three tails
in doubled coordinates. It checks the Weyl dimension identity for
each row and minimizes the defect cover over the three missing types.
See [the run](ten_intrinsic98.log). Rebuild into a new temporary
directory with rustc --edition 2021 -O -C overflow-checks=on and
compare stdout with the log. This is an exact small character check,
not a computation of D or a new physical probe.

The remaining alternatives are real hypotheses: finite-length
contamination of the field or cokernel, or excess equation relations
visible at the vertex. The argument does not classify those models or
decide their physical acceptability.
