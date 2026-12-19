# Can the published 376|376 fields carry the next charge?

**Decision, 2 December 2026:** do not fit a hidden transformation on the unchanged whole field/gauge quotient in either of the two symmetry classes below. Both fail necessary conditions before imposing an action. This is a deduction about extensions of the [published four-charge formulation, Tables 1 and 3](https://arxiv.org/abs/2101.11671v3), not a criticism of its four charges. No field equations enter the counts.

## Common test

Work at a nonzero purely temporal momentum in the split flat background. A regular translation-invariant local transformation must act there. The real supertranslation bracket is definite on Majorana labels there, up to the overall time/Fourier convention. Complexify and normalize the independent real labels. On the quotient by **actual gauge** the odd generators square to the identity and anticommute in pairs. For n such charges add the parity involution as a further Clifford generator. Each simple module for complex Cl(n+1) has dimension 2^floor((n+1)/2), and an invertible odd generator interchanges its parity spaces. Thus the dimension of each parity must be divisible by half that number. This test does not assert sufficiency.

## 1. Keeping the G2-covariant seven

Take a fixed nonzero real external spinor xi and hidden transformations T(xi,n) linear in the real internal seven-vector n. Assume the assignment is G2-equivariant on the same quotient. If the 11D square and all four manifest mixed brackets hold for one unit n, they hold on its entire orbit at this momentum. [G2 acts transitively on the unit six-sphere](https://math.ucr.edu/home/baez/octonions/node14.html). Homogeneity gives the square for arbitrary n. Polarizing that square gives the mutual brackets for seven independent n with the **same** xi. The manifest four are in the internal singlet; all eleven labels are independent. Eleven charges require 32 components per parity per Clifford copy. But 376 = 11 × 32 + 24. This does not assume all 32 charges or use brackets between hidden labels with different external spinors.

## 2. Keeping only one internal axis and its SU(3) stabilizer

A different proposal fixes an internal unit axis and asks for one new external Majorana quartet, not a seven-vector law. Assume its four charges and the manifest four are SU(3) singlets and obey the restricted 11D algebra. At pure time SU(3) fixes the momentum, all eight charges commute with it, and the bracket is nondegenerate. Every complex SU(3) multiplicity space must therefore have parity dimensions divisible by 8. The total passes (376 = 47 × 8), but the multiplicity spaces do not.

Here the calculation uses the field quotient at time, not a continuation of a null count. Diffeomorphisms remove h_(0M), form gauge removes C_(0IJ), and local spinor gauge removes psi_0. Write V = 1 + 3 + conjugate(3) for the complex internal seven, W = 3 trivial lines + V for the ten spatial directions. The surviving gauge potentials are Sym² W, exterior³ W, and W tensor 4(1+V). Table 3 supplies the gauge-invariant auxiliaries: bosons 5 trivial + 15V + exterior² V + 2 exterior³ V; fermions 8V. In particular the complex auxiliary three-form counts twice. These dimensions reproduce separately 55, 120, 320, 201 and 56. Algebraic elimination of auxiliaries would be an equation of motion and is not allowed here.

The symmetric SU(3) six occurs once in the metric, once in the three-form and twice in the bosonic auxiliaries. The gravitino contributes four copies and its auxiliaries none. Thus there are **4|4 copies, not a multiple of 8 per parity**. An independent check needs no highest-weight extraction: the centre of SU(3) splits each parity into eigenspaces of dimensions 112, 132 and 132. Neither 132-dimensional eigenspace can support eight singlet charges. The [exact character receipt](p05-hidden-charge-gate-20261202.json) includes all multiplicities; replay with:

    python3 scripts/offshell11/p05_hidden_charge_gate.py

## Independent review, 2 December

The reviewer checked the field and auxiliary content against Tables 1 and 3, derived the pure-time gauge ranks (11 metric, 45 form, 32 spinor), and found no gap in either obstruction under the stated hypotheses. As a separate arithmetic check, the dimensions in the three SU(3) centre eigenspaces are (19,18,18) for the metric, (42,39,39) for the form, and (51,75,75) for the bosonic auxiliaries. The gravitino gives (104,108,108) and its auxiliaries (8,24,24). This reproduces (112,132,132) in each parity without using the archived character computation. The reviewer did not rerun the receipt or reconstruct every gauge transformation from the prepotentials.

## Scope and next decision

Neither test excludes an isolated charge with less covariance, a different actual field/gauge quotient, or closure only up to equations. A momentum chart singular at pure time does not furnish the regular local transformations tested here. Neither test addresses the frozen scalar's null physical witness or proves irreducibility.

For an additive replacement retaining the original SU(3) quotient as a representation, the triplet, conjugate triplet, six and conjugate six each need at least four additional copies in each parity: at least 72 additional effective components per parity. This is a lower bound, not a proposed auxiliary multiplet. Do not add fields to meet a number. Reopen a transformation search only with an independently motivated field/gauge content, the corrected time-fibre character, and a specified way for any new fields to avoid extra physical waves. The physical benchmark match can proceed separately and cannot overturn a failed off-shell count.
