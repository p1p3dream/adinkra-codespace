# P05: A saturated rank-three side cannot have a zero- or rank-one-mismatch partner

The [both-saturated obstruction](p05_doublet_carrier_rank3_joint_outer_no-20261202.md) excludes (2,2). The following argument uses the cross equation on **only one** saturated side and the definition of mismatch on the other. It closes (2,0), (0,2), (2,1), and (1,2) for the fixed c=0 rank-three returns.

Use the same normalized cross equation, graph readouts, and ordering as in that proof. On the visible three-dimensional row space, a row u that kills the common middle readout has outer projection cE. Here E is the saturated side's four-by-eight outer row basis. This representation is unique; moreover u ↦ c is injective on these rows. Indeed if c=0, the outer part vanishes, hence both outer-channel readouts vanish. The middle readout already vanishes, so the saturated normalized equation gives u=0.

Write H=E Δ_sat,outer and B=E Δ_partner,outer, using the four columns from the two outer graph channels, restricted to the eight outer coordinates. In both orientations the exact determinant of B is −98444632650326943030576/249845220499670902374287, so B is invertible.

**Partner mismatch zero.** Its middle readout vanishes, hence so does the saturated side's middle readout because the two middle column spaces agree. Every row u therefore has the representation above. Its partner outer readouts give cB=0, so u=0. This contradicts the three-dimensional visible row space.

**Partner mismatch one.** All row readouts of every partner channel are confined to the same projective row line g in two coordinates. This follows by taking adjoints of the rank-one *concatenated* partner mismatch. In particular the common middle readout has rank at most one on the visible row space. At least two independent rows kill it. For each, cB belongs to the row span of diag(g,g), so the allowed c's lie in the two-plane with basis Z=diag(g,g) B⁻¹. By injectivity and dimension they exhaust that plane.

On a middle-killing row, the saturated normalized equation gives c=(cH) diag(S,S), where S is the first two columns of the saturated side's 2x6 multiplier. The same S appears in both outer channels. Thus Z=(ZH) diag(S,S). Stack the first and last two columns of each two-by-four matrix vertically to get a necessary linear system
[
 operatorname{stack}(ZH) S=operatorname{stack}(Z).
]
The four-by-four augmented matrix would have rank at most two. For g=(1,t), its entries are affine in t. Selected three-square minors have greatest common divisor one, certified by polynomial Bézout identities over the Gaussian rationals. For g=(0,1) the augmented matrix itself is invertible. Both conclusions hold in both orientations, with no signature or multiplier-rank assumption.

**What remains.** At rank three both mismatch ranks must now be at most one. Neither this result nor the both-saturated proof tests the four remaining ordered pairs. Higher H33 ranks and other return maps are outside scope.

[Exact checker](../../../scripts/offshell11/p05_six_rank_three_partner_line.py) · [Determinants and Bézout certificates](six-rank-three-partner-line-20261202.json)
