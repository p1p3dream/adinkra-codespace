# Beyond projective coefficient restrictions

Allow any constant rotation-equivariant linear projection of the
quartic coefficient of D_3, with no ideal or saturation hypothesis.
The image is a strict quotient of N killing all ordinary waves.
If that image is momentum-free it is eligible for [MIXED](MIXED.md).
Do not confuse a projection on coefficients with a supersymmetric
projector on the field module.

Over the complexified group the three targets in [PLANE](PLANE.md)
have multiplicity one. An arbitrary equivariant coefficient map
is equivalent for its kernel to retaining a subset of them. Here
are the nonempty choices, with the **retained** slots listed:

| Slots | Conclusion for the discarded image |
|---|---|
| 28314 | Cartan image, not free |
| 28314 and 1144 | contains the Cartan image as a direct summand, not free |
| 28314 and 17160 | isomorphic to N by the plane calculation, not free |
| all three | isomorphic to N, not free |
| 1144 alone | open |
| 17160 alone | open |
| 1144 and 17160 | open |

For the second line use the two cubic summands 1408 and 4224.
The coefficient map is induced by multiplication by a spinor.
Only 1408 can feed 1144, and only 4224 can feed 28314.
Indeed a highest weight in a tensor product with the spinor
differs from the other factor's highest weight by a spinor weight:
project a highest vector to that factor's highest coefficient.
If the projection vanished, take the maximal occupied weight of
that factor. All simple raises would have to kill its coefficients
since the other factor cannot contribute at a higher weight.
This would force that maximal weight to be the highest after all.
The [weight check](slots4.log) uses all 32 signs in doubled units.
Thus the two blocks act on disjoint sources and the joint image is
their direct sum over T. Passing first through N does not change
this image. The 28314-only block is exactly the Cartan image
by surjectivity of restriction on the cubic and the Cartan-power
description of the quartic. [ORBIT-CUT](ORBIT-CUT.md) excludes it.
The three open masks all discard the Cartan highest slot: none
comes from nonempty closed projective subschemes invariant under
Spin(11), because the highest fourth power survives on their support.
They require different tests; neither deficient vertex rank nor
an image with fewer coefficient labels proves freeness.
