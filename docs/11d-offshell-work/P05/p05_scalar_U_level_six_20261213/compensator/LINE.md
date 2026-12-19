# Ordinary three-form gauge fails even without prescribed parameter counts

Keep a finite sum of unconstrained scalar parents, the covariant local
setup of [the scalar theorem](SCALARS.md), and a charge-stable incoming
image. **Drop all Tor assumptions.** Instead take the literal linear
complex near zero

    parameters --G--> U^r --D--> equations,     DG=0,

with a regular free equation target. Require the ordinary origin spin
representation ker D(0)/im G(0) = 1 + 65 + 165 + 32 + 320. Do not
infer this requirement from the nonzero-null wave. No claim about a
particular kinetic normalization or the action of charges on these 583
classes is needed.

On a generic non-null line p=t n take the saturated incoming image over
the power series DVR. Let E be its reduction modulo the actual image
of G(0). This *measures* the lost gauge directions; no enlargement of
the gauge equivalence is being made. By DG=0 and torsion-freeness,
E embeds into the 583 and is a representation of the line stabilizer.
Then:

1. The generic field character after gauge is that of an **integer
   number d of entire scalar superfields**. This is a character and
   rank statement, not a splitting of lattices.
2. In E the multiplicities of the longitudinal 45 and transverse 120
   of the three-form must be **equal**. Each is zero or one. Thus
   ordinary longitudinal gauge with the transverse symbol retained
   is impossible, even with changed parameter homology.

## High-weight argument without a parameter resolution

Let A=im G(0) and C a covariant complement in the free field fibre.
Choose a frame through zero lifting the A basis by actual incoming
columns, and lift the C basis arbitrarily. This is a regular change
of frame since the constant determinant is a unit. In this frame the
charges have the block form

    Q(p) = [ P(p)  B(p) ]
           [ L(p)  R(p) ],   L(0)=0.

D kills the A columns identically. By gauge stability it also kills
their Q images, so D_C(p)L(p)=0. Consequently **every first derivative**
of L lands in ker D_C(0), the ordinary 583, of maximal doubled first
weight four. This is not a derivative of a generic projector.

Differentiate the full square for either half of the charges along
the matching null component as in [section 2](SCALARS.md). In the
two diagonal identities the errors are B(0)L' and L'B(0). The former
has output of height at most five, since B(0) is a charge block in
a covariant constant splitting. The latter has height at most four.
Project to net weight zero and average under transverse rotations.
The first normal identities therefore hold at all required high
heights on C and on the indexed transpose of A. **Only** the first
derivative and the origin fibre are used here. The three-word and
filtration proofs apply with A in place of the earlier embedded high
part of J(0). Hence W=U(0)^r/A agrees with d U(0) on all the pinned
rows, where d is its height-16 multiplicity.

## Reconstructing the generic inventory

As in [the line argument](../spinor/VERTEX.md),

    W = L(S N) + L(E).

Indeed reduce the exact quotient by the saturated image on the line.
The free quotient has its generic stabilizer character. Both N and E
are outer invariant since a spin lift reverses the line and one
transverse axis. Here the inverse restriction L is a virtual character
map, not a section on operators.

The Spin(10) possibilities in E, ordered as 1,10,54,45,120,paired
spinor 32,paired vector-spinor 288, have upper multiplicities
(2,1,1,1,1,2,1). Under inverse restriction these lift respectively to

    1,   11-1,   65-11,   55-11+1,   165-55+11-1,   32,   320-32.

All rows in the [functional](functional.txt) except 55 are untouched.
So f(W)=0 forces the equality in item 2. For item 1, subtract d U(0).
On every high pinned row and on every absent row outside those seven
small spacetime types, L(S(N-d S*)) must vanish. These rows have a
**15-column unit minor**: [pivots](line.log) in the order of [the
package inventory](../mixed/sieve.log), by triangular interlacing
[line.rs](line.rs). No restriction to a single scalar box is used.
The argument permits d=0. If the origin solutions are also charge
stable, d=0 is impossible: D vanishes generically, hence identically;
W itself would be 583. Its dual would embed into a sum of dual scalars,
and the 65 alone generates at least 65536 there under contractions
by [the endpoint argument](../spinor/VERTEX.md), projecting onto
one nonzero scalar component. Thus with charge-stable ordinary origin
solutions the generic field rank is at least 2^32.

## An operational test

It suffices that one incoming column on the line, after division
by its common power of t **in the saturation test only**, represent
a nonzero longitudinal three-form class in E. The 45 must then be
present by irreducibility. To rule out the 120 it suffices, for
example, to have a regular gauge-invariant readout with first nonzero
coefficient on the line inducing the exterior symbol n wedge on the
three-form in the 583. More precisely the leading coefficient on the
whole field frame must kill A and be nonzero on that 120. Such a
readout kills every saturated column too, so E cannot contain the
120. Alternatively a total gauge rank loss below 165 suffices.

In the [ordinary comparator](../../p05_117_origin_ordinary_comparator_20261209/README.md)
the three-form column is n wedge from two-forms and the field strength
has the same exterior symbol on three-forms. The gauge image has
45 three-form directions, and the strength detects the complementary
120. The symmetric and spinor gradients add 11 and 32: total ordinary
loss 88. Thus the ordinary line data fail this test. This is not a
claim that an unidentified alternative has those same arrows.

[Axis control](gauge_axis.rs) checks signed wedge slots and transverse
contraction on all eleven axes. The two implementations use inverse
interlacing and short-root signs respectively. Of 288 subcharacters,
144 obey equality; at loss 88 the **only** one has counts
(2,0,1,0,0,1,0), not the ordinary (1,1,0,1,0,1,0). So dimension 88
alone does not suffice. [Log](gauge_axis.log). Changing the origin
spectrum, allowing non-scalar generators, or changing the meaning of
physical states requires a separate argument. The nonzero-null 256
and matched-image defect 329273 are not used as fibre dimensions here.
