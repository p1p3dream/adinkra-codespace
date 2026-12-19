# A local obstruction to deleting fields with two spinor derivatives

**Statement.** Work in characteristic zero on the ordinary linear
eleven-dimensional pure-spinor presentation, with the resolution,
metric gauge symbols and comparison assumptions of [MIXED](MIXED.md)
and [OPPOSITE](OPPOSITE.md). Write T for the momentum germ at the
origin, N for the incoming quotient before field equations, and H
for the strict supertranslation algebra. Take a finite collection of
Spin(11)-covariant strict maps from N into unrestricted theta
superfields with finite coefficient spaces. Use the parity shifts
appropriate to each coefficient. Suppose each output is homogeneous
of weight one or two, where a spinor derivative has weight one and
a momentum has weight two. If the joint map L is nonzero, then

    im L is not free over T.
    Equivalently, 0 -> ker L -> N -> im L -> 0
    cannot delete a free field module by this construction.

The obstruction is to freeness of the **actual image**, not to
onto-ness at a presentation fibre, and not a failure of the charge
algebra. It holds without adding an assumption of a self-pairing.
It excludes these deletions before any further requirement on waves.

## Exhaustion

[ORDER2](ORDER2.md) identifies the complete weight-two space, including
the momentum term. Complete reducibility reduces a simultaneous list
to its row subspaces in the multiplicity spaces: changing basis and
discarding redundant rows preserves the kernel and hence the image
up to isomorphism. Ten types have multiplicity one; four have
multiplicity two. For a double type track absent, second anchor alone,
a line with first coordinate nonzero, or both. The lines in the
third class still range over an entire affine line.

Read the following cases in order, skipping a case only when its
premise fails. There is no inference that intersections of two
separately excluded kernels must themselves be excluded.

| First applicable premise | Exclusion, including the indicated extra rows |
|---|---|
| 274560 | [same kernel as G](TWO-FLIPS.md), then [G lists](GD-HOOK.md) |
| 137280 | [Cartan pair reduction](CARTAN-THREE.md) |
| 302016 | [J lists](JFINITE.md) |
| any 36960 | [AB lists](AB-LOW.md) |
| no 4224 left | [low outputs](HEIGHT42.md) and [coverage](COVERAGE.md) |
| full 4224 plane | [CD lists](CD-LOW.md) |
| one 4224 and any of 5280,28512,45056,91520,160160,3520 | [support bounds](C1-SINGLES.md) |
| a nonpure 10240 direction is available | [three-exception argument](T-LOW.md) |
| a nonpure 1408 direction is available | [joint determinants](H-LOW.md); the only possible extra rows now are further 1408, pure 10240 or 24960 |
| a nonempty subset of pure 10240, pure 1408, 24960 with the 4224 | [common intermediate](C1-PURE.md) |
| the 4224 alone | [rotation](ROTATION4224.md) and [resonances](RESONANCE.md) |

[Enumeration](weight2_cover.rs) checks the partition against the symbol
inventory: [262143 nonempty patterns](weight2_cover.log), not 262143
sampled parameter points. Coverage of the continuous parameters comes
from the proofs, not the enumeration.

For simultaneous weight-one outputs, replace each by the entire
spinor of its opposite derivatives. This postcomposition is injective
on a regular theta target over T: a vector killed by every c_i is
killed by every bracket, hence by a nonzero linear momentum form;
the target is torsion-free. The spinor of outputs is covariant and
strict with its parity shift. All resulting outputs have weight two
and the joint kernel is unchanged. A weight-zero output from N is
zero by [generation](FIRST-ORDER.md). This argument does not split
a sum of different weights *inside* one output.

## An intrinsic necessary condition under a grading

Give theta degree 1 and momentum degree -2, so the charges and opposite
derivatives have degree -1. Let N surject in degree zero onto a finite
T-free graded strict module C, with all maps equivariant. If C is
nonzero, its vertex fibre must have a charge socle component of theta
degree **at least three**. Here the socle means simultaneous kernel
of the 32 charges, not the space of physical waves.

Indeed, take equivariant projections of C/mC onto its graded socle
summands and lift to homogeneous T-linear functionals on C with
these coefficient targets. One can lift a homogeneous equivariant
basis from the fibre by splitting in each degree; the basis is free
by Nakayama and the rank. Coinduce each functional l to the map

    v -> (h -> l(h v)),     h in H,

using the right-translation action on Hom_T(H,T) and the usual
parity shifts. In theta coordinates this is the regular superfield:
evaluation of ordered charge words at theta zero gives an invertible
triangular system with unit exterior leading terms. If l selects
degree d at the vertex, the word of length j reads degree d+j
modulo momenta; the resulting strict map on the cubic cover lowers
degree by d. Equivalently its opposite PBW expansion has weight d.
This also follows directly by grading the triangular system.

The maps together are injective on the fibre: their kernel is an
exterior-algebra submodule disjoint from the socle by the empty-word
evaluation. Any nonzero such submodule meets the socle by nilpotence.
A unit minor gives injectivity over T. All fibre degrees lie in
0 through 32 by the original surjection. If every socle degree were
at most two this would realize C as a forbidden free image.

This last statement does not give a bound on ungraded deformations.
Higher weights, constrained targets and other gauge presentations are
not excluded. In particular this is not full strict off-shell
irreducibility. The 256 states at nonzero null momentum, ordinary
origin dimension 583, matched-image defect 329273 and the ordinary +2
versus raw -4 normal conventions are unchanged.
