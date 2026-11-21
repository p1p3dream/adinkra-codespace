# Typed null-operator ledger

This ledger fixes the interfaces that caused false positive and false
negative screens. It is a preflight contract, not an off-shell theorem.

| Interface | Required identity | Failure caught |
| --- | --- | --- |
| Physical vector and covector | In the null basis, `g(v_i,w_j)=δ_ij/2`; a lower physical `v_i` index contracts through `Γ_upper(v_i)=2Γ_lower(w_i)`. For four-forms, `B_I=CΓ_lowerI`, `Z_I=Γ_upperI C^-1`, and `Σ_(i<j) B_(I;ij)Z_(I;ij)=-16`. | A formal `Γ(v_1...v_4)` substitution used the wrong curvature-index variance. |
| Cyclic source and PBW mask | The exact 32-label map is `theta_mask=~bit_reverse(formal_mask)` with the sealed coefficient sign. Formal radical generators occupy the first 16 labels. Therefore `N=16−popcount(theta_mask>>16)`. | Counting the first theta half as the formal radical produced a false metric-theorem challenge. |
| Left and right superderivatives | `D` acts by left Clifford multiplication; `Q_a X=-alpha(X)d_a` acts from the graded right. The active-Fock parity factor on left radical `D` must be retained. | Omitting it gave the strict spinor parent scalar the wrong sign. |
| Invariant `L` and pure radical words | An `L` factor adds one radical and its paired active label. A pure radical charge/exterior word adds only its radical label. The active Fock word in a beta projection is the actual active mask, not a partner inferred from every radical. | The first typed four-form scalar test manufactured active partners and wrong witnesses. |
| Radical Fock action | A radical Fock **state** is an 8-bit state, while a radical Clifford **generator** has one of 16 labels. Apply the generator with the pinned creation/annihilation circuit `prime_act`; never encode it by `state | (1<<generator)`. | A preliminary six-channel high screen packed generator labels as Fock bits and produced invalid ranks. |
| Spinor label transport | Keep physical spinor, canonical `D`-dual label, and canonical Fock label as distinct types. The currently tested transforms are `T·S` to `D`-dual and `S` to Fock, with `T²=1`; applying `T` both when exporting and consuming Fock coefficients double-transports the label. | The first six-channel vector-spinor high screen had an ambiguous source ABI. |
| Source and image | For a tensor-valued parent, every scalar coefficient component must satisfy `M_σ u=N_old u=0` separately; a total coupled Spin(9) type label does not establish this. `M_σ u=N_old u=0` is source membership. `Fhat u≠0` is an image test. The intrinsic null image is `I_σ/sI_σ`, not pointwise `im(Fhat mod s)`. A scalar-isotypic projection of `u` may be constrained even when raw `u` is not. | A fixed-frame scalar overlap was mistaken for a raw curvature-source lift. |

Before a new GPU stream, record the physical index variance, spinor-label
type, exterior/PBW order, grading `theta degree−2(momentum degree)`, source
constraints, target image, and full weight-block coverage. A nonzero sampled
block can exclude membership; a zero sampled block cannot establish it.
The four-mode seal is normal, byte-identical replay, memcheck, and
synccheck, with a mutation that changes a declared witness.

Anchors: `constrained-construction-regular-cyclic-source-bridge-proof-20260913.md`,
`constrained-construction-scalar14-operator-coordinate-contract-20260913.md`,
`P06/actual-image-metric-grade16-cyclic-bridge-audit.json`,
`P06/actual-image-curvature-fourform-typed-scalar-unit-v2.json`, and
`direct-splitting-spinor-parent-strict-independent-audit-20261031.md`.
