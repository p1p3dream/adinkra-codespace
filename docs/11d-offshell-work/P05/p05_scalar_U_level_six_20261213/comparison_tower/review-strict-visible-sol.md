# Independent hand review: visibility and 120 prices

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

Source: Sol review turn 01a27585-5209-7a51-afc2-f01de0d91038,
2026-12-14 17:07:27 UTC. The response below is verbatim.
See [audit index](VISIBLE-120-REVIEW.md) for hashes and the implemented
clipping correction. Editorial clarification: separation on H is
weaker than separation on the whole fibre. In isolation K intersect
H = 0 and K contained in H do not imply one another.

---

## A. Verdict

**`STRICT-VISIBLE` passes.** Detecting non-solutions by regular component rows means \(K\subseteq H\). Merely separating the intrinsic solutions means \(K\cap H=0\), which is weaker. The solution-continuation obstruction is separate: every punctured wave image has zero projection onto the five ordinary vertex types in an equivariant component frame. That vanishing persists under limits, so the limits cannot span an injectively observed ordinary \(H\). Torsion-freeness alone says nothing about such limits.

**`EXACT120` passes with one clipping correction.** The separate integer character-relaxation optima are **302,852** for the gauge jump and **1,416,986** for field invisibility. They cannot occur together. Neither is a measurement of the actual WAVE120 lattice.

## B. Certificate and scope

- **Clipping must preserve parity.** Clipping every first coordinate to 10, as written, changes incidence for odd labels. The repair is to clip to 10 for even labels and 9 for odd labels. Any column meeting the price support has second coordinate at most that same-parity cap. Clipping therefore preserves all priced rows and strictly lowers the Weyl dimension. An out-of-grid column cannot be visibility-tight. The saved grid already contains both clipped cases, so the correction does not change either optimum.
- **Incompatible equality:** The jump dual leaves `44440` as the sole extra tight column. Its multiplicity \(t\) gives \(g_{44200}=2-t\) and \(g_{44220}=3-t\). Thus \(t\le2\) and every jump minimizer needs `44220`. No visibility-tight column supplies that row, contradicting \(g\le Rk\).
- **Target:** The zero-intrinsic-kernel construction transfers all **1,416,986** invisible directions to the target. With an ordinary 583 intrinsic kernel, the dual charges only its 65 type, leaving a target lower bound of **1,416,921**. The specific point-added construction leaves the target unchanged.

## C. Checks performed

Read both notes, the verifier source and final transcript, and checked the inverse-restriction, dual inequalities, clipping, and equality arguments against the upstream visibility proof. No build, replay, jobs, edits, or forwarding.
