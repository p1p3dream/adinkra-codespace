# Gauge-invariant potentials and the typed component target

19 November 2026. Scope: the Lorentz-typed linear source section and its standard vector gauge lift. This records a constructive auxiliary-extended component branch and a separate obstruction to the unchanged descendant. Neither result closes the full physical F/K checklist or the 77-column calculation.

## Four gauge-invariant three-form potentials

Under the corrected source projector, the four weight-five closed curvature representatives from the earlier eight-channel solve are all valid. For their potentials, form the five-column gauge residual matrix from the four retained potentials and the existing exact potential. The GPU evaluates all 456,302 formal rows per column at target component 012: all eleven vector gauge parameters, the complete degree-four exterior band, all formal momenta in the degree-two exterior band, and all symmetric degree-two momentum terms. Every residual column is a multiple of the fifth. The exact multiples are

```text
(9216, -171584, -6048, -90992, 1).
```

Subtracting each multiple times the exact potential leaves four strictly gauge-invariant potentials without changing their four-form curvatures. The checked potential maps are Lorentz intertwiners in the typed H and D representations, so vanishing on one coordinate of the irreducible target three-form implies the full identity. All device modes match and seven selected rows agree with an independent normal-order calculation. A scalar gauge-sign mutation changes the matrix.

## Transport the derivative spinor before the physical comparison

The index of D F is the dual spinor. The pinned Clifford map acting on physical curl registers uses the fundamental spinor. The new adapter transports D F by the inverse charge matrix before applying the Clifford split. Known physical input columns are recovered exactly after this transport.

The full four-dimensional curvature space still fails the unchanged descendant relation. The three H-only lines produce rank three in the primitive quotient already on the formal leading momentum-times-D4 band. The selected minor has determinant 570,324,896 mod 1,073,741,783. The independent scalar coefficient excludes the fourth line because none of the first three has a scalar block. Therefore no nonzero combination of these four weight-five curvatures obeys the unchanged physical descendant as an off-shell polynomial identity.

## A positive auxiliary-extended branch

Split the derivative of a strictly invariant potential at the potential level, using the three-form Clifford decomposition. The fundamental-spinor one-form output is a gravitino potential. The other two summands are primitive spinor three- and two-forms, of dimensions 3,520 and 1,408. Because this split is linear on D A, all three projected outputs inherit the full source gauge identity. They are defined without inverse momenta.

After forming the independent target curl, its standard Rarita-Schwinger Euler image has rank four as a space of sampled differential operators. The first three lines are already independent on H-only inputs. The independent formal target curvature and Euler maps agree, and 2,376 Noether momentum-coefficient checks vanish. The gamma-traceless slice of the physical target null fiber has Euler kernel 144 and pure gauge 16, giving the full 128. This is a target equation and polarization check, not an equality of source and target cohomology.

One fixed combination gives a stronger component statement. In the unshifted five-potential order above it is

```text
(1, 0, 0, 1, 81776).
```

Together with the typed Eq. (25) metric, it reaches all 66 metric, 165 three-form, and 352 gravitino component potential coordinates. The metric rank is 65 from the dual gamma-traceless H block plus one independent scale. The three-form has a nonzero top H(D3) coefficient, so its invariant image contains the irreducible 165. The gravitino has both a nonzero gamma-traceless 320 from H(D4) and a nonzero trace 32 from the independent scalar D3 jet. These highest source jet blocks are independent, and the momentum corrections are lower triangular in the available source jet orders.

Consequently polynomial component-jet sections can be chosen by taking constant right inverses of the highest blocks and solving the finite triangular system. If L is the resulting component extraction and S is such a section, then L S = I. The target component gauge arrows G lift as S G. The explicitly split component-jet quotient uses the additional invisible directions I - S L, and maps onto the standard component gauge and curvature complex. This is an existence result for component jets, not a proof that this jet gauge section is induced by a local differential operator on full source superfields. Nor does it show that the supersymmetry action descends to this quotient. Those distinctions prevent identifying the 44+84|128 reachability check with an irreducible off-shell multiplet.

## Receipts

The [artifact folder](../results/fk_eq40_20261031/physical-dual-typed-descendant-check-20261119/) contains the strict gauge matrix, its compressed binary coefficients, the four-line obstruction, the Euler and Noether checks, and the full component-jet reachability certificate. The strict gauge receipt SHA-256 is `910273459c2527e414b1eb29432a7966e42e79ae332fdb5236f67e429e0a2b94`. The full component-jet receipt SHA-256 is `f69da995f3633c198605b2e04525a3ef370d9fe3d37d96329a44b9c7cf406819`.

The [first-local-gauge and Ward continuation](physical-fk-dual-local-gauge-and-susy-boundary-20261119.md) certifies the exact typed vector gauge kernel and shows that the polynomial jet section does not yield a supersymmetric component quotient or an undressed local superfield lift of the two remaining component gauge arrows.
