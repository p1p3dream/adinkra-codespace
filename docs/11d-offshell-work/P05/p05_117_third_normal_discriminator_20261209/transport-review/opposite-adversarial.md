# Opposite cochain reconstruction: absolute and relative maps

**Verdict.** For the stipulated same-section raw-edge prescription the equality closes through the tested orders by **one** relative conjugation and count parity. The deposited pointwise files do not identify separately prescribed historical negative sections or retracts with that reconstruction.

## Same-section prescription (the actual reconstructed edge)

Use the same numerical S_j to transport the two reference momenta ±p₀ to the respective absolute ±p, since vector transport is linear. Then the absolute opposite operation in chart j is G_j=S_j g S_j⁻¹, not a constant ambient matrix and not a common G imposed on both charts. In raw seed coordinates, the relative transition in either sign is the same U=S_alpha⁻¹S_beta. The minus input and output markings in those raw frames are respectively g I_+ and P_+ g⁻¹, suppressing cochain representation and the left marking identifications. Therefore
\[
 M_-=P_+g^{-1} U g I_+,\qquad M_+=P_+ U I_+ .
\]
One can equivalently say the relative transition is g⁻¹Ug **after** pulling back the minus marked frames to plus. One must not use g⁻¹Ug already at the raw stage and then also phase the input and detector. The chart-dependent absolute reversals do not give a commuting naturality square for U with g on both ends: in absolute coordinates their difference corresponds precisely to this single residual conjugation.

The signed g reverses both off-diagonal blocks of the transition, leaves s and δ unchanged, and does not reverse the chosen physical normal. The inverse phases on the detector are essential to this calculation; no residual entry-specific phase remains after writing the same I_+,P_+ on both sides. What remains is U of the opposite axis. The actual count-five gates force even angular degree in both tested normal coefficients, so they give the same operator in common left marked coordinates. In particular the scalar equality here is **not** an assumption that T commutes with g or that multiplication by g transfers the same raw matrix entry unchanged. The archived positive relative U, signed g, and stipulation that the chosen opposite uses the same absolute chart sections suffice for this result.

## A different, common-absolute-G prescription

Let S_{j,+}, j=alpha,beta, map the positive reference fibre into the absolute positive chart, and write T_+=S_{alpha,+}^{−1}S_{beta,+}. These are the conventions of the archived Cartan algebraic overlap. Distinguish between G, one reversal in the **absolute** chart over each curve point, and D_j, the change from plus reference coordinates to minus reference coordinates. Then define
$$
 S_{j,-}=G S_{j,+}D_j^{-1} ,\qquad
 T_-=D_{alpha}T_+D_{beta}^{-1}.
$$
For this alternative prescription the first relation defines the absolute construction and the second follows by cancellation. The cochain representation (f(x)\mapsto f(g^{-1}x)) respects this product order. The same formula applies with induced maps on the genuine gauge/selected quotients once equivariance is used. One may choose a common absolute G by conjugating the fixed seed momentum reversal with the **alpha** positive section, and then using that same G in the beta absolute section definition. Although the fixed seed g flips both reference slashes, it fixes the nine transverse directions: on the noncollinear absolute p=αk+v+βell that fixed numerical matrix gives −αk+v−βell, not −p. Thus g itself is not an absolute common reversal there. Equivalently, an opposite reconstruction can be defined directly on reference charts by the second formula.

In transported reference coordinates D has already been absorbed, so the transition is just T_+. In native separate reference arrays D=g^−1 (for the paired-label convention), the relative transition is g^−1 T_+ g. Applying that conjugation once more after changing the endpoint coordinates is double counting. Conversely, one cannot decide between them just by naming the negative momentum while keeping the same reference arrays. Nor can one replace G by two unrelated chartwise reversals: their ratio remains between the two sections in the transition and may be a nontrivial stabilizer.

At the cochain level use the same signed D_i for the active and radical coordinates. Write C_j for the induced marking identification on the left simple, suppressing the cochain representation notation on D. The precise transport needed is
$$
 I_{j,-}= D_j I_{j,+} C_j^{-1},\qquad
 P_{j,-}= C_j P_{j,+}D_j^{-1}.
$$
Then (M_-=C_{alpha}M_+C_{beta}^{-1}), not the adjoint inverse in general. When the markings are both carried to common transported coordinates, C_alpha=C_beta=I in those coordinates and the two matrices coincide. A different reciprocal pairing basis must be carried on both endpoints before comparing their scalar coefficients. The scalar adjoint leaves a real rational even scalar unchanged; the central deck affects odd labels and left parities, not an even conjugation performed consistently.

## File audit and exact missing binding for historical charts

* The offline-spin and algebraic-overlap documents construct the two positive local sections and the relative transition. They do not independently prescribe two absolute negative sections with a recorded common reversal relating both to the positive pair.
* The paired-label document and selected-opposite-v2.json (52688bd3…) fix the reference phases: g^−1 acts +i on the radical half and −i on active labels. The JSON scope is transport of the actual fixed-chart selected generator at the recorded gravitational point, expressly not a two-sided pairing. The relative label identity is correct, including simultaneously replacing v by g^−1v. It is not a witness for a second absolute chart diagram.
* source/normalization-receipt.json says no opposite orientation was applied in the positive exact +1 normalization. The separate audit.log checks transported negative anchor +1 with 31 of 44 phase signs changed on both primal and dual; 13 keep sign. This is what contravariance requires: a detector component transforms by the inverse phase of its matched seed coordinate. An unchanged detector would already disagree termwise in those 31 slots, even at the anchor. The negative check is explicitly transported, not an independent overlap evaluation.
* The second-normal decision states the opposite edge is the matched transport of *both* maps, which is the choice for which the algebra applies. It does not turn the old pointwise control into proof that a separately fitted negative endpoint functional or historical negative PTI is exactly that transported functional. To assert that stronger claim one needs the actual signed negative chart comparison with the stipulated same-section prescription (or its equivalent relative cochain identity), plus the I/P intertwining identities including their normal jets and any scalar normalizations. A single residue unit value is not this arrow.

For the particular reconstructed scalar at first and second orders, the isolated mistake T(A)↔T(−A) would not alter the result if the same w and detector are otherwise used: every surviving angular monomial has an even number of mixed rail factors by the count condition. This does not make a mismatched frame, detector phase, or chart stabilizer harmless. For example, even with an exact matched differential, replacing only the negative beta inclusion by (I_{beta,-}(1+cδ²)) and its own projection by ((1+cδ²)^{-1}P_{beta,-}) preserves its residue, +1 normalization in its own chart, unit splitting, and the first jet. It changes the second normal of the opposite cross-edge by c. Thus the historical identification cannot be inferred from all the recorded point and first-order data.

In the stipulated reconstructed transport convention, 9 and 93/2 on both sides and the linear-Gram residual 174 are consistent; no independent negative scalar computation is being claimed. No old coefficient, rank, or higher-order test rerun.
