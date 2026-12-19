# What survives completion

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. There are three distinct questions

Keep the unextended algebra and torsion-free gauge quotient of
[STRICT-VISIBLE](STRICT-VISIBLE.md). Distinguish (i) the volume
identity, (ii) presence of **both** signs and (iii) existence of a
strictly smaller positive rank. In infinite dimension a proper
subspace can have the same cardinal dimension. For a topological
test also specify whether submodules must be closed. Use modules
over T, not distributions supported on a mass shell. Scalar
extension in the statements below must preserve the stated action,
observations and ranks. A compact-finite argument over complex
coefficients alone does not give a rational lattice without descent.

## B1. Continuous operators

For a Hausdorff module with continuous operators, write r=p², z
for the central spin involution and w for the alternating volume
of the 32 Q's. The operators

    B± = z w ± a r^8

are continuous finite expressions. As in [TWO-KERNELS](TWO-KERNELS.md)
they commute with all charges and Spin, and B+ B- = 0. The kernels
are closed and saturated since the quotients embed in the field
module. They sum directly after algebraic inversion of r, by the
idempotents (1 ± z w / (a r^8))/2. This need not be a topological
direct sum at the cone. No spectral theorem, integration over modes
or finite-generation assumption enters.

Both signs occur generically iff neither B is zero on the module:
use the product relation, torsion-freeness and the difference
2 a r^8. Thus a continuous completion retaining a dense invariant
core retains **exactly** the signs of the core. Already an injection
of a two-sign core suffices, and so does an equivariant quotient
having both signs. In particular a separated completion of a
finite strict visible field with injective core retains both,
provided the completion is still torsion-free. This statement
is about the actual field after gauge: completing a complex and
then taking a quotient can change it. A purely formal m-adic
module has no ordinary nonzero momentum evaluations as such:
a polynomial with nonzero constant term and vanishing at that
point acts invertibly. One needs a separate punctured realization.

## B2. Compact-finite core even when the whole action is not locally finite

Suppose the complex action admits the compact real form Spin(11)
with continuous averaging on L, dense compact-finite vectors A,
and continuous covariant charges and momentum multiplication.
Assume that the compact-finite modules carry the required Spin
action by algebraic continuation. This applies, for example, to
a product of finite harmonic types with continuous equivariant
operations. For a real noncompact group its **maximal compact
subgroup alone is not this hypothesis**. Work over a characteristic
zero splitting field in this argument, or with a rational core
whose base change gives A. For the rank witness use the core
over the claimed base.

A is stable under T and Q since the labels are finite-dimensional.
The natural map A/mA -> L/mL is injective. Indeed, for an element
of A in the image of V tensor L -> L by momentum multiplication,
project any preimage onto the finitely many compact types of the
image by isotypic averaging. Its image is unchanged. The projected
preimage is compact-finite (the translates of each character
projection span a finite matrix-coefficient space), hence belongs
to V tensor A. This is for the actual algebraic mL, not an
unexamined replacement by its closure. Regular rows restrict to
A, so the invisible dimension on A is at most that on L.

* Infinite generic rank: one nonzero compact-finite vector, its
  finite Spin span and at most 2^32 ordered words generate a
  positive finite-rank invariant T-submodule. Its fraction-span
  intersection with L is saturated and still finite rank. This
  proves the algebraic rank obstruction, not necessarily a
  decomposition by signs. For a **closed** witness it suffices
  that continuous T-linear rows into a Hausdorff topological
  ring T separate sections. Take a fraction basis of the finite
  submodule. Membership in the intersection is exactly vanishing
  of all augmented row minors of size one larger than the basis:
  on any finite fraction span separating rows span the dual by
  clearing denominators. The minors are continuous.
* Finite generic rank: assume some actual punctured-null fibre is
  nonzero and Hausdorff with continuous specialization. Density
  makes the corresponding fibre of A nonzero. By the cone/DVR
  argument of [BOUNDARY117, B1](BOUNDARY117.md) the dimension
  of A/mA is at least 65536, so if K has dimension at most 583
  some local row on A is nonzero. Divide A by the common kernel
  **on sections** of all its local rows. This is an invariant
  torsion-free quotient. It embeds locally into a finite free
  module by a generic basis of rows, hence is finite locally.
  Its invisible vertex space is the image of the old invisible
  space: every row descends and the map on fibres is onto.
  The local visibility argument therefore forces both signs on
  this quotient, hence also on A and on L. The two closed volume
  kernels have strictly intermediate rank.

There is another useful criterion even without averaging: one
nonzero continuous equivariant row family to T tensor E with E
finite gives a closed saturated kernel after stacking all PBW
translates. In infinite rank this has finite positive generic
**codimension**, not finite rank. If the finite image has small
invisible space, it also forces both signs upstairs. None of
these arguments automatically supplies such a family from a
nonequivariant observation with infinite orbit.

Even without compact averaging, the same quotient argument works
in finite generic rank as soon as a nonzero local row is available
and the finite quotient has algebraic Spin jets. In particular
this does not require algebraicity of the entire representation.
Sol turn 01a275a3-8ba2-76f0-809c-b924e87a7763 checked the finite
core quotient step. A zero row family and no compact core would
require a different argument.

## B3. Pure spinors: no need to commute cohomology with completion

[Cederwall, section 2](https://arxiv.org/pdf/1001.0112#page=2)
uses the scalar pure-spinor field and BRST differential, with
nonminimal differential formed by adding the derivative in the
conjugate variables. See also [the integration and singularity
discussion](https://arxiv.org/pdf/0912.1814#page=7). A manifestly
supersymmetric BV action is not an assertion of simplicity of its
linearized fields modulo gauge.

For the minimal polynomial ghost-number field slot the incoming
quotient is precisely N of [OPPOSITE](OPPOSITE.md). Its two
polynomial volume kernels both carry the punctured wave. In the
nonminimal complex consider the ordinary polynomials independent
of nonminimal variables. The extra differential vanishes there.
Suppose these field polynomials are admitted, their equation
polynomials inject in the enlarged equation space, and the actual
enlarged gauge image is killed by the **total** enlarged outgoing
differential (also true of its closure for a continuous differential
into a Hausdorff space). The minimal gauge goes to enlarged gauge
by inclusion of complexes. Then the induced map from N to the enlarged field
quotient is injective: if a minimal field becomes gauge, its
minimal D₃ image is zero, and N -> A⁴ is injective as a T-module
by the generic comparison and torsion-freeness in
[ACTUAL117](ACTUAL117.md). This argument needs neither a
nonminimal contracting homotopy nor permission to discard poles.

Hence in this standard linear reading both signs survive. At
infinite rank N itself gives a finite-rank saturated witness
after taking its fraction-span intersection, with the closedness
qualification above. If instead only the physical BRST cohomology
is kept, the generic physical rank is zero; that is not the field
module before equations. A different distributional quotient or
function space killing minimal equation polynomials would need
its own proof of the hypotheses. No counterexample to the stated
test follows from the published action.

## B4. Harmonics and limits of the claim

An infinite tower alone does not identify a full eleven-momentum
module. [Bandos, D=10 and D=11](https://arxiv.org/abs/1705.09550)
uses on-shell analytic superfields for tree amplitudes.
[Ketov, pp. 9-10](https://arxiv.org/pdf/hep-th/9806009#page=10)
discusses the infinite auxiliary tower in a **four-dimensional**
N=2 setting. [Becker et al.](https://arxiv.org/abs/2101.11671)
keep four supersymmetries off shell in eleven dimensions.
None supplies the requested counterexample. For harmonic modes
with a dense equivariant finite-type core, apply B2; for an
unconstrained regular theta factor with spectator harmonics,
the left regular Clifford module already has both signs (the
unit and the volume are independent PBW elements). A projection
or constraint requires checking what survives.

This is not a classification of arbitrary continuous representations
of Spin(1,10), nor a claim that every topology admits averaging,
a separated quotient, or a continuous generic projection. In
particular without a surviving core or a finite quotient the
operator identity alone does not prove both signs occur.

### Explicit warning about the two signs

For a control, take the incidence ring R in [PAIR-TOWER, B3](PAIR-TOWER.md),
but **do not** use its central charges. Base-change just one N+
of TWO-KERNELS to R. This field B is torsion-free over T: R is
flat over T by the smooth incidence projection, and N+ embeds in
a finite free module. It has mB=B. Its punctured cone fibre contains
the pullback of the ordinary wave. Use precisely the base sections
of this wave in B/rB and the inclusion equation of PAIR-TOWER B1.
The same local-section argument as B3 proves the kernel and first
normal. All these unextended fields satisfy B+ = 0 identically.

Now take the countable product with copies of B carrying identity
equations in all the other slots. This is the completion of the
finite-support sequences for the product topology. For example,
over complex constants equip each countable algebraic factor with
the locally convex direct sum topology in a basis (complete,
with all linear maps between such factors continuous). The Spin
action is continuous there: each basis vector has finite orbit
span, and over a compact group neighborhood the sup of any
continuous seminorm on translates is again a continuous seminorm.
The product need not be locally finite: take entries of unbounded
Spin type from the incidence coordinates. Equivalently a nonzero
finite type of sections times powers of a highest-weight coordinate
of q gives unbounded highest weights. Taking a fibre commutes
with this product since the point ideal has finitely many generators.
Consequently the wave still has dimension 256, but one sign
vanishes throughout and the other operator is injective.

This control shows why the volume identity **alone**, even with
a punctured wave, is insufficient. It has empty vertex and obvious
projections onto slots; it does not satisfy local indecomposability
or pass the rank test. It is not offered as a physical model.

## C. Checks

Sol turn 01a2759e-65f7-7443-b837-a0e52ec3e544 checked the averaging
argument and identified the need for the Hausdorff fibre and a
separate closedness condition. Turn 01a275a6-0300-7680-8535-c1fe93d31890
checked the compact-core and minimal-injection arguments and requested
the total-differential clarification above. The product control is
a separate example. The two volume signs on N use the
existing audited [two-kernel proof](review-actual117-checks.md).
The specialization and closure conditions above are hypotheses,
not an asserted analytic completion of a published interacting action.
