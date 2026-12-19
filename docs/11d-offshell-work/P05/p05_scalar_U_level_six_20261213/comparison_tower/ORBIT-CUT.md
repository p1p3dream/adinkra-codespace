# Closing the pure-line cut under rotations

**Decision for reduced sets.** No nonempty Spin(11)-stable reduced
family of pure lines produces a momentum-free discarded module by
the simultaneous evaluation construction of [POINT-CUT](POINT-CUT.md).
Here momentum-free means free over the momentum ring at the vertex.
We keep the eleven vector quadrics and work after complexification.
This does not prohibit jets normal to the Cartan orbit, constraints
involving other theta levels, or arbitrary charge-compatible quotients.

## Which module is tested?

Take the image of N under evaluation into the product of C_x over the
lines of the given family. Write B for the homogeneous coordinate ring
of its reduced projective closure. Composing at each x with the
injection [v] -> d_x v identifies the simultaneous image with

    im (D_3 : B_3 tensor exterior(theta) -> B_4 tensor exterior(theta))

over T. Indeed Γ₃ surjects onto B₃ and quartic evaluation is injective
on B₄ by definition, also coefficientwise in momentum. This is an
identity of modules, not an assertion that the image commutes with
specialization. It need not equal the torsion-free incoming cokernel.

There are only two nonempty closed invariant supports. For clarity,
in the five-mode spin model a nonzero spinor can be rotated to have
nonzero vacuum coefficient, by irreducibility. Normalize that
coefficient to one. The chart elimination of [OPPOSITE](OPPOSITE.md)
sets the one- and two-form parts to zero by triangular spin operations.
The remaining vector quadrics eliminate degrees four and five and
require the triple to be decomposable or zero, by the five skew
Pfaffians. The GL(5) subgroup acts transitively on nonzero decomposable
triples, after projectivization and vacuum normalization. The zero
triple gives the Cartan orbit. Its ring uses all 66 quadrics as in
[the Cartan restriction](../../p05_full32_cartan_restriction_rank-20261203.md).
The larger orbit has the Cartan one in its closure by scaling the
triple. These statements concern complex orbits; invariance under
the connected real Lorentz group implies invariance of the algebraic
closure under its complexification.

The full eleven-quadric ring is reduced under the same graded
resolution premise: the chart is reduced by the Pfaffian description.
In detail, invert any nonzero skew coordinate to eliminate three
variables. Nilpotents left over could only have support at the skew
origin, impossible by the depth bound 10-3 from the Pfaffian
resolution in OPPOSITE. Rotates cover the punctured cone; at the
spinor origin the depth bound 32-9 excludes finite-length nilpotents.
So evaluation on the larger orbit uses B=Γ. In this case D_3 on N
is generically injective and N is torsion-free by the [parent
comparison](../../p05_117_transverse_restriction_20261212/regular/strict_parent/README.md).
The image is isomorphic to N, not T-free since Tor_1 has dimension 98.

## Why even the Cartan-only cut fails

Here B is the reduced Cartan ring. The [saturation proof](SATURATION.md)
already gives a nonsummand saturated image of D_2 in the field term.
One cannot infer nonfreeness of im D_3 immediately: there is generic
degree-three cohomology. Instead use the following transpose argument.

Pass to the [regular graph section](../../p05_full32_cartan_artinian_null_exhaustion-20261203.md)
by sixteen linear forms l, leaving sixteen variables a. Change the
odd coordinates correspondingly to eta,xi so contraction is
l partial_eta + a partial_xi. Set l=eta=0. This is a chain map for
**all** momenta: the wedge perturbation respects the ideal and
projects to the restricted symmetric bilinear. At zero momentum
the projection is a quasi-isomorphism by regularity. Over the local
momentum ring cancel unit pairs in the two complexes. Each term is
finite; only adjacent eliminations affect a given degree. The map
between the resulting minimal complexes induces isomorphisms modulo
the maximal ideal, so is a termwise isomorphism by Nakayama.
No charge intertwining is needed in this step.

In particular freeness of im D_3 and the summand property of the
saturation of im D_2 are separately unchanged by this passage.
Unit pairs contribute only free summands or zero to an image;
saturating a block [identity, zero] adds only that coordinate
summand. Conversely a stably free module over the local ring is
free. The summand test is freeness of the quotient by the saturation.

On the Artinian section the [socle at degree six](../../p05_full32_cartan_artinian_equation_surplus-20261203.md)
pairs the polynomial coefficients in complementary degrees perfectly.
Use also the top exterior product in sixteen xi variables. For u
of exterior degree r, writing brackets for the two top coefficients,

    [ (D_p u) v ] = (-1)^(r+1) [ u (D_(-p) v) ].

Contraction is a derivation whose top coefficient vanishes, while
moving the negative wedge term past u gives the displayed sign
against the positive wedge term at reversed momentum. Thus the map
from degree three to four is the transpose of that from two to
three at opposite momentum, up to units on the two sides. The
[sign check](orbit_cut.log) covers every mask and generator for both
terms and detects an unreversed momentum.

For any matrix F between free modules over this local domain,
ker F^t is the annihilator of the saturated image S of F. Conversely
the annihilator of ker F^t is S, by passing to the fraction field
and clearing denominators. Hence im F^t is free iff ker F^t is
a summand iff S is a summand (take annihilators of split submodules).
Apply this with F=D_2(-p) on the section. SATURATION gives positive
primitive image order, at least 4397 in the even internal block,
so the saturated image is **not** a summand. Consequently the
Cartan evaluation image im D_3 is not free over T either.

This is a vertex obstruction, not a rank-drop heuristic. In
particular a scalar common factor alone would not prove it. No
ordinary waves or existing rank certificates were recomputed.
The finite-point counterexample remains valid without rotations.
Neither taking all points nor taking just the Cartan orbit turns
it into a Lorentz-covariant mixed deletion of the specified type.

## Direct chain splitting for the graph projection

Here is a second proof of the transfer, with no assumption about
cancelling lambda coordinates within a single term. Let X be the
whole Cartan complex and Y the graph quotient, including the deletion
of eta. In degree j the map pi from X to Y is onto and has a T-linear
section sigma_j (choose constant coefficient lifts). Write L=ker pi.
The contraction part of D takes eta to l, and multiplication by the
wedge perturbation preserves the ideal (l,eta), so L is a subcomplex
over the **whole** momentum ring. At p=0 the full complex is the total
Koszul complex on l,a. Take the l-Koszul homology first, filtering by
the number of xi letters. Regularity gives exactly B/(l) in eta-degree
zero and zero otherwise. The projection is the augmentation on this
page and identifies the remaining a differential. The coefficient
grading is respected by the projection; equivalently take each finite
strand of fixed lambda plus theta degree. Hence L mod m is exact,
including at both ends of every strand.

Choose a contracting homotopy h0 there using complements of cycles.
Lift its matrices by constants to h on L. Set U=D h + h D on L.
It commutes with D and is the identity modulo m in every finite
free term, so H=h U^(-1) exists over the local ring and D H + H D=1.
In fact the lifted h can preserve strand degree, so U-1 raises this
degree by two and its inverse is a finite geometric sum per term.
The section error F=D sigma - sigma D_Y lands in L and satisfies
D F + F D_Y=0. Thus sigma - H F is a chain section:
the error becomes F - D H F + H F D_Y=0. This explicitly gives
X isomorphic over T to Y plus L as complexes, not as charge modules.

On L the operators D H and H D are complementary idempotents, since
D H D=D. The boundaries are direct summands. In degree three the
saturation of the incoming image on X is therefore the direct sum of
the saturation on Y with an actual direct summand on L. The outgoing
image is likewise the direct sum of the outgoing image on Y and a
free summand. This proves both transfers in both directions.
The generic Cartan degree-three cohomology has dimension 131072
by the cited Artinian surplus calculation. Consequently im D_3 and
the torsion-free incoming cokernel even have **different ranks**.

The chart proof above uses the explicit degree-independent reduction
in OPPOSITE (see also the signed [slice checks](slice.log)). It gives
reducedness for the whole graded ring, in particular in degree four,
not merely cubic interpolation. The unipotents eliminating the one-
and two-form slots are triangular with invertible diagonal on the
vacuum chart and have inverse obtained by reversing them. Thus this
is also an ideal calculation with the eliminated coordinates retained
as smooth parameters. The residual skew matrix has rank zero or two;
a nonzero decomposable triple can be taken to the first three-word by
a change of basis. This establishes the two orbits without assuming
transitivity on the eleven-quadric cone.

The graph regularity used here is the specific Hilbert and
annihilator proof in the linked regular graph calculation. It
exhibits a regular system of parameters, hence also the required
Cohen-Macaulay property of the Cartan coefficient ring there.
Replacing p by -p in SATURATION is a local ring automorphism
preserving the maximal ideal and all the stated orders.
