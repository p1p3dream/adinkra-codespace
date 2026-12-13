# Third excited 84: 58344 exact source-only preflight

B5 highest weight (4,1,1,1,0) has Weyl dimension 58344. The multiplicity-one D5 weights (a,1,1,b,0), a=1,2,3,4 and b=0,1, have respective dimensions (120,210), (945,1728), (4312,8085), (14784,28160). The exact integer signed Weyl alternant in the calibrated odd single-creator chart gives 4,16,30,38 low directions at j=1,3,5,7. The actual fixed-chart deck switches j↔16−j and geometry sign, preserving the last-weight-zero branches. There is no self-paired j8. Hence the positive descent uses 88 directions, not 176.

In V⊗15400 the mark is the extra ell times the second-excited mark: ell⊗ell⊗ell⊗(ell∧u), u=w₂∧w₃∧w₄, k=w₁ and ell=w₆/2. Its boost −4 space is the unique transverse 84 by the exact boost character, so the Cartan 58344 exhausts that ambient extreme space. All three explicit vector slots contract with k with coefficient +1; i_k on the form gives +u. The new ell contraction against matched p_delta is also +1. This verifies the signed abstract mark, not eight marked branch projections.

The third extra momentum factor gives reference t⁻¹ in the established one-parameter normalization. At constant invariant order the exponent is d+μ−1 in J-even, with input eigenvalue (−1)^(μ−1). On the mark μ=−4, odd counts pass unchanged under the half-trace; d=1,3 give powers −4,−2. Count five corresponds to the unit ordinary read at constant invariant order under the inherited selected comparator, not to a newly evaluated coefficient.

| μ | compact types | Necessary negative d |
|---|---|---|
| −4 | 84 | 1,3 |
| −3 | 36+126+594 | 0,2 |
| −2 | 2·84+231+924+2457 | 1 |
| −1 | 36+126+2·594+910+3900+7700 | 0 |
| 0 | 2·84+231+924+2·2457+2772+12375 | none |
| +1,+2,+3,+4 | same compact types as opposite μ | none |

The separate compact calculation expands the B5 Weyl numerator against the nine noncompact root factors, extracts the B4 dominant coefficients, and independently checks the dimension sum. Full support of the signed raw regularity equations and a nonzero ordinary read would still be necessary for a positive result. The next necessary test would first require the actual eight-branch signed marked atlas, good-prime lowering and fresh native inverse transport. No values from older marks can be substituted. Nothing here grants physical evaluation.

Replay count.rs and compact.rs with rustc --edition=2021 -O -C overflow-checks=yes and compare generated logs. No seed access.
