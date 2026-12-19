# Full transverse-triplet first derivative, and the ordinary finite-tilt target

**Absolute coefficient confirmed and extended.** The [native charge anchor](p05_omega_native_charge_anchor-20261202.md) was replayed first without the mixed input and then with its full comparison; the latter reproduced the receipt byte-for-byte. It uses the vector auxiliary equation X=∂7 t. The following calculation tests additional insertions without changing that equation, the charge frame or the outgoing normalization.

## Twelve columns locked before evaluating the ordinary mixed response

In the conventions of the [slice](six-hyper-and-first-transverse-coupling-20261202.md), put z=z1, w=bar(z3) and omega=z∧w. At p7=0 the unit geometric gauge scalar b7=e7∧omega and all sixteen ordered pairs of active charges applied to b7 span four bosonic dimensions. On this span the native triplet is determined by b7↦0 and the symmetric harmonic coefficient of each native ordered double descendant. We checked consistency on **all** the spanning columns, not just four independent ones. This gives three independent triplet insertions, fixed without looking at the transverse derivative:

| Ordinary transverse input | Native symmetric triplet t | Nonzero transverse rows per charge | Output rank over the four charges |
|---|---|---:|---:|
| H = z⊗z | diag(0,1) | 16 | 2 |
| w⊗w | diag(1,0) | 16 | 2 |
| b8 = e8∧omega | off-diagonals i, diagonals 0 | 32 | 4 |

The comparison uses the same untilted vector calibration and the held-out second vector axis. For each input and each charge Q4 through Q7, compare the native auxiliary-induced gaugino to the derivative of the ordinary 0i gravitino curvature. The latter is the derivative of psi_i minus delta_(i7) psi_0 at the base momentum; this retains any pure-gauge base contribution. All 288 transverse coordinates agree on all 12 columns. The joined response has rank 4, and flipping the auxiliary sign gives residual rank 4. This is a first-order, one-root result after eliminating the auxiliary. It is not a match of the two theories at general tilted momentum.

## What the physical wave operator must propagate

The stabilizer of the tilt is SU(2) acting on the z1,z3 doublet. On its maximal weight +2, the ordinary physical bosons at the reference momentum are z⊗z, w⊗w, z⊗w+w⊗z, and e_i∧omega for i=2,3,4,7,8. Indeed the nine transverse vector directions contain two vectors of weight +1 and five of weight 0. The symmetric square gives three weight +2 components, and the exterior cube gives five. The trace removes none. This is one *complex weight space*, with the opposite weight supplied by the real structure.

The checker acts on all eight bosons and their eight independent fermion partners in the authenticated ordinary wave arrays. With the rotation transport of the slice note, the projected charges have constant and linear terms from E and Γ1Γ7 E. Both terms preserve this 8|8 space. The t⁰, t¹ and t² coefficients of all 64 brackets agree with twice diag(8 I4,8 t² I4) on the exactly null curve. At nonzero real tilt the complex eight-charge Clifford algebra is Mat(16), so this 16-dimensional **physical** module for the eight selected charges is simple. This is not off-shell irreducibility of the ordinary scalar superfield. Nor does 8|8 replace the 104|104 result: that orbit started with the entire six and conjugate six, not a single stabilizer weight.

In spacetime components this bosonic sector has the wave content of a six-dimensional Maxwell field C_(a omega), a=0,1,2,3,4,7, and four scalars (three metric components and b8). The Maxwell field supplies four physical polarizations. This identifies a complete ordinary physical target for the candidate quadratic action on this weight. It does not establish that the candidate has the correct pole, residue or gauge kernel away from the slice.

[Receipt](six-auxiliary-panel-20261202.json) and [checker](../../../scripts/offshell11/p05_six_auxiliary_panel.py). Replay: python3 scripts/offshell11/p05_six_auxiliary_panel.py.

**Independent review, 2 December:** Read-only inspection found no counterexample under the archived charge and free-action conventions; the reviewer did not rerun the calculations. The harmonic projection uses regular gauge parameters: the higher harmonic modes can be removed, the doublet cannot. The degree-one compensating gauge term contributes to the cubic response and is retained. The outgoing calibration is an isomorphism only on the four-dimensional on-shell gaugino span. The twelve columns test that span after auxiliary elimination, with the base pure-gauge contribution included in the differentiated curvature. The [ordinary bosonic kinetic](ordinary-root-kinetic-20261202.md) is now available as a separate target for the finite-momentum comparison.
