# Exact quotient and closure test for the linearized four-form descendant

19 November 2026. This note diagnoses the higher-weight four-form line from the [frozen-section calculation](physical-fk-certified-lift-curvature-20261119.md). It supplies a local Bianchi-compatible target split, not a corrected physical source map.

## The two missing Lorentz types

On spinor-valued forms set (W=\Gamma_a e^a\wedge) and (T=\Gamma^a\iota_a). The Clifford algebra gives ([T,W]=11-2k) on degree (k). On the band (W^j u_{k-j}) with (T u_{k-j}=0), (WT) has eigenvalue (j(11-2k+j+1)). Direct arithmetic matches the pinned physical descendant map (-W^2/4) against all 1,760 gravitino-curl basis columns. Its image occupies the degree-four bands with eigenvalues 12, 21 and 32. The excluded bands 0 and 5 are the primitive spinor four-form (dimension 5,280) and the Clifford wedge of the primitive spinor three-form (dimension 3,520).

The earlier pure-scale (p_0D_{16}D_1D_0) witness has nonzero projections in **both** primitive channels, with 322 and 165 nonzero coefficients, respectively. Subtracting just its Lorentz-equivariant quotient representative is not a repair: it violates the spacetime Bianchi identity in 162 entries, and the corresponding projected curl fails closure in 45 entries. The two defects cancel only in the original descendant. Because the physical image contains each of its three types once and none of the two quotient types, the Lorentz-equivariant algebraic left inverse is unique.

## A local split that preserves closure

Split before taking the spacetime curl:

\[
 D A_3 = -\tfrac14 W^2\psi + U_3 + W U_2,
 \qquad T U_3 = T U_2 = 0.
\]

Here (\psi) is a spinor one-form, (U_3) is the 3,520, and (U_2) the 1,408. The exact projector then gives

\[
 D G_4 = -\tfrac14 W^2(p\wedge\psi) + p\wedge(U_3+W U_2).
\]

Both terms are individually closed, and no inverse momentum is used. This was checked on the actual pure-scale coefficient at all eleven formal momenta and all 55 mixed quadratic momentum coefficients for each Bianchi identity. At each nonzero momentum, including null, the closed descendant quotient has dimension (3840-320=3520): the 320 consists of the image of the closed spinor two-forms, since (W^2) is injective on spinor three-forms and commutes with (p\wedge). These dimensions refer to target spaces and do not supply gauge-compatible auxiliary source fields.

## The resulting gravitino still fails the frozen gauge lift

The exact potential split was tested on the eleven frozen source lifts, both for the nonzero four-form potential and for its one retained exact-potential ambiguity. The GPU evaluated 29,040 selected (q_0D^2) potential coefficients; the ordered-D implementation independently reproduced fourteen signed cells. The resulting two gravitino-curl responses each have 306 nonzero (p_0^2D^3) coefficients in the tested triples. A two-by-two rational minor with determinant (630784/225) proves that adding any multiple of the retained exact potential cannot cancel this residual. Replay and all three sanitizer modes match. An inverted scalar gauge sign produces a different matrix.

The next homogeneous gravitino inventory has 39 potential maps across (D^4H,pD^2H,p^2H,D^3\Psi,pD\Psi). Four are exact spinor gradients, leaving 35 operator channels for nonzero curls. This is a complexified Lorentz Hom inventory, not a gauge solution. It should now be realized and tested only in the [properly typed dual source section](physical-fk-first-gauge-boost-dictionary-20261119.md).

## Receipts

- [Clifford quotient](../results/fk_eq40_20261031/physical-certified-lift-curvature-replays-20261119/descendant-clifford-quotient.json), SHA-256 `a3aaa5713d4e3a27640a2894a844a24f1aafd178bad5ff717428e4ae4e564b27`.
- [Potential split](../results/fk_eq40_20261031/physical-certified-lift-curvature-replays-20261119/descendant-potential-split.json), SHA-256 `703576a94776846b1eacbaf761b32024199b6ebf97c3cd7a08dbb8911afc51ff`.
- [Gauge minor](../results/fk_eq40_20261031/physical-closed-descendant-gauge-probe-20261119/gauge-projection-receipt.json), SHA-256 `4f5c3acb8af1e4c5e459e9f06fd6b6688cc8e990daf83b0b645c9bf8d33aa217`.
