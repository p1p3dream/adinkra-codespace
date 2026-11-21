# Internal component import contract

Date: 2026-10-28. Scope: exact interpretation of the six frozen legacy payloads as formal polynomial arrays. This contract does not identify their coefficients with a specific real-space normalization of the printed 11D transformation laws.

## Ring and momentum

Use `R = Q[p0,...,p10]` with algebraically independent commuting variables. In this contract the `p` variables are formal symbols exactly as stored. No substitution `partial -> +/- i p`, no null-cone reduction and no complex field rephasing occurs on import. A Fourier adapter, if needed, is a separate typed map with its own certificate. The optional `Q(i)` scalar type is not used by this import.

## Field and basis types

- Bosons: 66 independent symmetric metric entries followed by 165 ordered three-form entries, total 231. The device-only 232nd boson stride is padding and must be discarded.
- Fermions: 11 vector slots with 32 spinor entries each, spinor fastest, total 352.
- Gauge parameters: 11 vector, 55 two-form and 32 spinor entries, total 98. Reducibility maps are separate arrows, not additional field-level gauge images.
- Charge indices: 32. Unordered charge pairs enumerate `0 <= alpha <= beta < 32` in alpha-major order, total 528.
- The Majorana gamma and charge arrays are the signed-permutation payload in `H1760MJ1`. Their internal Clifford, charge and translation identities have independent small exact controls in `component-samples-v4.json`.

## Operator coefficients

| Payload | Typed operator in the stored convention | Degree / scaling |
| --- | --- | --- |
| `QGAUGEP1` BF | fermion to boson, `32 x 231 x 352` | Constant integer numerator. |
| `QGAUGEP1` six_FB | boson to fermion, `11 x 32 x 352 x 231` | Coefficient of formal `p_a`; divide by 6 **exactly once** to obtain FB. |
| `EQSUSYP1` KB | boson Euler block, `66 x 231 x 231` inside a 232 stride | Homogeneous degree two; sector normalizations recorded in the report, not silently applied to raw KB. |
| `EQSUSYP1` KF | fermion Euler block, `11 x 352 x 352` | Homogeneous degree one. |
| `BOSGAUH1` H, TR | bosonic lift numerator and translation bilinear | H has 528 x 66 x 231 entries; TR has 11 x 528 entries. Physical lift denominators are 72 in the metric sector and 54 in the form sector. |
| `FERMEUH1` R, J9, H9 | fermionic inverse, Euler and gauge lift numerators | J9 and H9 are divided by 54 in the recorded closure identity. |
| `GHSTHOM1` H2, H3 | reducibility/ghost homotopies | Keep separate typed domains and their recorded denominators; do not add their image to field-level gauge image. |

The exact bytes, offsets, little-endian integer widths and file hashes are in `legacy-layouts.json`. The v2 runner audit binds producer inputs and four-mode receipts. The v4 sample verifier rehashes every payload, reconstructs selected entries, and checks exact mutations. None of these sampled controls is a complete new replay.

## Acceptance boundary

This contract removes phase ambiguity from **binary-to-formal-map import** by doing no phase conversion. It does not close the paper-to-array normalization, physical interpretation, or P02's complete closure replay. An adapter may implement this internal import without claiming that P00's external source-convention audit is complete; promotion beyond a fixture remains gated by the handoff's P00/P01 acceptance review.
