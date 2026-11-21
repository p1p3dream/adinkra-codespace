# Frozen P04 form11 two-arrow commutant: exact first-jet obstruction

**Scope.** This is a necessary projector test on the frozen P04 degree-(0,1) auxiliary candidate, not an off-shell multiplet or an irreducibility theorem. The old fermion is (F=V\otimes S=32\oplus320). The candidate has two auxiliary copies of the Lorentz vector (W=\Lambda^1V^*). Its frozen arrows are the constant (X_\beta:F\to W^2) and momentum-linear (Y_\alpha:W^2\to F). No other return arrow acts on this form11 source block in this frozen two-arrow diagram.

The [full X receipt](../results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json), SHA `c617cbbe60a7e649362313ce29d5d7aa956582c799bd33d4a11c1af60d20e898`, reconstructs the pinned gamma action on all 11,264 charge/vector/spinor inputs. Its target ranks at both 65521 and 65537 are **22, 110, 330** for the two-copy form11, form55 and form165 blocks. The exact physical two-channel minors are (1,-1,1). The [independent all-row audit](../results/direct_splitting_p04_repeated_form_projector_20261101/independent_v1.json), SHA `e88942ff4cdc5eeb0ccb0ef4eed55b67824cd7a610a2e87d7e9624f15b362467`, reproduces these ranks and minors. A full target rank at one prime is already a characteristic-zero surjectivity certificate; the second prime is a replay control.

The isotypic step is essential. (X) is a constant Spin(11)-equivariant map, with its form-index variance checked in the archived [form11 covariance receipt](../results/direct_splitting_p04_aux_form1_composition_20261031/variance_canary.json), SHA `0533b784bd42411f7f34ebe0bd1b60f26530529dcef4fed50465b72cb8762e75`. The characteristic-zero source (S_{\rm charge}\otimes F) is semisimple. Its (W)-isotypic summand maps only to the (W^2) auxiliary summand, since the other six active auxiliary irreps are inequivalent to (W). The rank-22 projection therefore proves surjectivity **from this source isotypic summand**, not merely surjectivity after discarding possible off-block output. This rules out cancellation by off-block auxiliary maps on those inputs.

Let (P_{32}=\frac1{11}\Gamma_v\Gamma^u) be the normalized gamma-trace projector on (F). The exact induced projector on the two vector copies is

\[
P_W=\frac1{11}\begin{pmatrix}1&-1\\-10&10\end{pmatrix}.
\]

It is idempotent, and (P_WX=XP_{32}) on every old-fermion basis input and every output charge/form cell. Thus the constant (X) arrow **alone** permits a nontrivial split between the old (32) and (320), with corresponding one-copy vector projector. The [two-arrow receipt](../results/direct_splitting_p04_form11_two_arrow_commutant_20261101/receipt.json), SHA `73ae71c0471b35b299e70b0ad02bd31c6c8c8916e46ee04d8d82bcf5d13cd1ca`, checks (P_{32}^2=P_{32}) on all 352 old basis inputs and the full (X) intertwining. Its [independent replay](../results/direct_splitting_p04_form11_two_arrow_commutant_20261101/independent_v1.json), SHA `4d757a09e09fdec58b14a96320ebdd9997a064667d81451a788dc8f13ebb0690`, agrees.

The return arrow removes that split. At (p=e_0), (P_{32}Y_1-Y_1P_W) has 7,744 nonzero exact cells. The first is form axis (0), charge (0), copy (0), output vector/spinor ((0,17)):

\[
(P_{32}Y_1)_{0,17}=-\frac{1512}{1331},\qquad
(Y_1P_W)_{0,17}=\frac{5391}{242},\qquad
\Delta=-\frac{62325}{2662}\ne0.
\]

For the six degree-zero commutant unknowns ((a,b,P_{00},P_{01},P_{10},P_{11})), where (P_F(0)=aP_{32}+b(I-P_{32})), the 7,744 nonzero (X) equations have **exact rational rank 4** and kernel spanned by the identity and trace split. Adding the 7,744 nonzero first-jet (Y) equations raises the rank to **5**, leaving only the common identity. The [exact linear-system receipt](../results/direct_splitting_p04_form11_two_arrow_commutant_20261101/linear_rank_v1.json), SHA `ad4376da0ea21ed9cbd73d585643cf2fed59767b25a8f82fa69dfd805e1d0ac0`, saves independent rows and both kernel vectors. The [independent rational replay](../results/direct_splitting_p04_form11_two_arrow_commutant_20261101/linear_rank_independent_v1.json), SHA `14be16218acba6a629fbf3438e9713bb47ca97aacaf88274ff69d1c0f218d8bb`, reconstructs every equation and rank.

**Derivative-mixing boundary.** The full projector may have arbitrary polynomial momentum corrections and may mix auxiliary Lorentz types at positive derivative order. Such terms cannot repair this obstruction: (X) has degree zero, (Y) has degree one and the form11-to-old-fermion return block has no degree-zero arrow. Consequently the degree-one return equation is exactly (P_F(0)Y_1=Y_1P_A(0)); (P_1Y_1) starts at degree two. The rank-5 result forces (a=b). For an idempotent projector, the constant old-fermion action is therefore either zero on both (32,320) or identity on both, not a (32/320) split. This says nothing about a projector supported on other fields, a nonscalar positive-degree extension with a common old constant term, changed arrows, gauge quotient, or an enlarged compensating module.

The frozen P04 candidate already fails other closure blocks. No full SUSY module, gauge-quotient projector, physical scalar splitting, or 11D off-shell irreducibility follows from this bounded commutant gate. The separate strict fourform330 theta10-leading first-lift no-scalar theorem concerns a different parent and is not used here.
