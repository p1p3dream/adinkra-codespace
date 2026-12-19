# Standalone 117: block-resolved first-order reciprocity

**Exact result on the tested common-frame overlap:** each normalized block defect is 18, and both block contrasts vanish. For these reconstructed maps the matrix defect is 18 times the identity, not merely an operator of average 18. A single relative scalar continuation of the pairing therefore restores first-order reciprocity on this edge. With the original fixed Gram the defect is still 18.

| Actual left sector | Ordinary trace of one signed transition derivative | Normalized per sign | Reciprocal ordinary trace | Normalized reciprocal defect |
|---|---:|---:|---:|---:|
| 44 | 396 | 9 | 792 | 18 |
| 84 | 756 | 9 | 1512 | 18 |
| 128 | 1152 | 9 | 2304 | 18 |
| All 256 | 2304 | 9 | 4608 | 18 |

## Sector contractions without a second physical computation

The [marked trace bridge](../p05_117_marked_morita_trace_bridge_20261209/README.md) supplies signed PBW columns and rational duals on the **left** 256-state Fock space. Its even highest masks are 0 and 192. Reading those columns and duals gives P44 and P84 as sums of matching outer products, and P128 as their odd complement. Their traces, pairwise products, idempotence and completeness were checked on the actual matrices; they are not assigned by a Casimir eigenvalue or guessed from the dimensions. The three matrices and orientation are in [projectors.json](projectors/projectors.json).

For each sector the read is the ordinary trace of the operator times its projector, divided by the sector dimension. The exact signed Clifford checks in [audit.json](moments/audit.json) cover all 256 ordered charge pairs per sector. The normalized two-charge trace is the same signed active metric in all three sectors; the one-charge parity-twisted traces vanish. The [rail audit](moments/README.md) verifies these identities cover every term entering the earlier detector: a raw radical letter carries left parity, so the right-only term of a mixed substitution has two left parities, not one. An isolated parity would give opposite signs on 128 and the even sectors, but does not occur. Reversing the annihilator sign fails on all 16 nonzero pairings per sector. The projector sign/overlap controls and wrong-dimension normalization also fail as expected.

These equalities hold before attaching any Taylor coefficient. Consequently the new sector stencils have the *same* coefficients as the full normalized trace on every operator in its first-order alphabet. We reused the sealed rational result 9 (receipt 00a84944), not just its modular check, without rerunning the 20,855-entry sum. Opposite momentum reverses the transverse axis, not the geometric normal; the normalized plus and minus jets have the same sign. [Sector receipt](decision.json).

## Why there is no hidden matrix defect in these frames

Equal traces alone cannot settle that question. The following extra facts concern the **actual first-order operator before taking the left trace**:

1. On the marked degree-four equation the inclusion is b ↦ b ⊗ w, and the projection is componentwise id ⊗ ell, with ell including the count-five cut and compensated compact-singlet projection. The input w is in the compact scalar **cochain** frame used to construct the standalone 117, not just a singlet class after passing to cohomology. Thus the compressed even map transforms under the compact rotation of the axis by left conjugation. The degree-three map agrees on this regular common frame by intertwining the normalized differential. Neither endpoint inserts an independently chosen left matrix.
2. The count selection allows at most two mixed substitutions at first order. Each mixed theta substitution contributes on the left only identity or a charge times parity. Two such substitutions, or one active Euler slot, therefore contribute only identity, a charge times parity, or two charges. The lambda substitutions have identity on the left. Neither the fixed marks nor the multiplicity projection enlarges this space. See the [independent audit of the untraced operators](scope/clifford-addendum.md).
3. The axis dependence at this order is constant or quadratic. For Spin(9) its only possible nonconstant fixed-radius type is the symmetric traceless vector tensor 44. But the allowed left operator space is a quotient of one scalar, the charge spinor 16, and the antisymmetric charge pairs. The last have character equal to the sum of the vector two- and three-forms (36 and 84); the symmetric charge product is just the Clifford metric. None admits the 44, whose highest weight is twice the first vector weight. The only invariant in the allowed left image is the identity. The [exact character/word control](scope/left_image.log) also rejects two extensions of the argument that would be invalid: retaining a bare parity, or applying the two-charge bound to four-charge terms.

Thus for each signed edge with the documented common compact action the first derivative is 9 I. Taking the even graded adjoint does not change a scalar. In particular there are no unseen off-diagonal or within-sector first-order terms for this construction. The argument is not an assertion that all operators on the 256 states commute with the charges or that some unrelated historical retract must have this property.

## What changing the pairing means

Write the strict edge equation as M_minus^st B_alpha M_plus = B_beta. With M_plus and M_minus equal to I + 9δ I modulo δ² in the transported frames, the left side is (1 + 18δ)B modulo δ² when B_alpha=B. Choosing B_beta=(1+18δ)B gives equality to that order. This is a **relative choice of continued pairing**, not a change of coordinates preserving the sealed Gram, and multiplying both endpoint forms by the same scalar does not remove the original defect. No assertion about all edges, higher orders, bracket homotopies, a global action or a changed spectrum follows.

The [next-order character preflight](next/README.md) finds exactly one allowed 44 in exterior degree four of the charge spinor. At second order an axis-dependent matrix could therefore be invisible to all three sector traces. This is a proposed signed matrix test, not a nonzero coefficient. No old rank, bracket, physical pairing or trace aggregate was rerun. The 256 nonzero-null physical states, 583 ordinary origin cohomology, 329273 matched-image defect and ordinary +2 versus raw −4 conventions are unchanged.
