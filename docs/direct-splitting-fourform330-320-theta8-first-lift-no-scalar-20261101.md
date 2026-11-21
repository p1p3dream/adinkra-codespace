# Strict fourform 330: no scalar-positive degree-eight first lift

## Scoped theorem

Fix the split nonzero-null momentum $p_0$ and the projected first-$D$ equation $P_{320}D A=0$ on the fourform 330 parent. Suppose a regular Grassmann expansion has degree-eight coefficient $A_8$ and a degree-ten correction $A_{10}$ satisfying
\[
P_{320}\partial_\theta A_8=0,
\qquad
P_{320}\partial_\theta A_{10}
=-P_{320}(C\!\not p_0\,\theta)A_8.
\]
Then the full Spin(9)-scalar leading output $L_{330}A_8$ is zero. Thus **no scalar-positive degree-eight leading symbol has a regular first lift** in this projected-constraint family. The proof holds on the ambient fourform source and therefore also on any stricter componentwise source submodule.

This is a first-lift statement at the fixed null frame, not a full kernel classification, generic-null lattice theorem, or physical-quotient result. Higher leading Grassmann degrees and other constraints remain open.

## Exact finite certificate

The [degree-eight source character](../results/direct_splitting_fourform330_d1_20261031/theta8_preflight.json) has 280 Spin(9)-singlet channels at radical grades $k=0,\ldots,8$, with counts $(3,15,32,57,66,57,32,15,3)$. The 180 channels at $k=3,4,5$ are the only ones that can contribute to any of the three functionals used below. The [outer-support receipt](../results/direct_splitting_fourform330_d1_20261031/theta8_outer_support.json), SHA-256 `66afe3feebd4e13c553d3e2e4bbfba249e9fd180c9c088b88eb3074f7bfcd022`, checks the actual corrected spinor bridge: radical labels are $0,\ldots,15$, while all 16 nonzero entries of $C\!\not p_0\,\theta$ use active labels $16,\ldots,31$. Momentum multiplication therefore preserves radical degree. The selected $P_{320}\partial_\theta$ output rows have target radical degrees $j=3,4$ and delete one theta generator; $L_{330}$ lands at radical degree three and deletes two. All three maps vanish on the other 100 source channels by degree support.

Let $D$ denote the 4,000 selected complex coordinates of the zero-momentum projected derivative. Let $T_1,\ldots,T_{12}$ be the pullbacks, along momentum multiplication, of the complete 12-dimensional left-nullspace of the 444-channel degree-ten correction image on all 372 invariant degree-nine $W_{320}$ target coordinates. Every solvable first lift has $T_m(A_8)=0$. The [complete target audit](../results/direct_splitting_fourform330_d1_20261031/theta9_target_all372_independent_audit.json), SHA-256 `1c263e7fdd120da0b1a263d7321b1cb328cd37c966f4eb4e3bd8e3fa7ca05fe0`, and [independent correction-image audit](../results/direct_splitting_fourform330_d1_20261031/theta10_coupled_separator_independent_audit.json), SHA-256 `13bed1a9c50b207d27b059a592bd40b2e4f48ab56502a98cbbd4f565d8dab09c`, bind this target and its exact correction cokernel. The [12-dual receipt](../results/direct_splitting_fourform330_d1_20261031/theta10_coupled_left_nullspace.json), SHA-256 `7febeac00f0892507e627582c49941a744124e0d02c1d2aee9fefb2eaccc944b`, checks every dual against every correction column.

The [all-source pullback receipt](../results/direct_splitting_fourform330_d1_20261031/theta8_allsource_theta10_obstruction_pullback.json), SHA-256 `43314814e43860b7945e86b03d023420286fc574ac8148ca3997a139a382ebe6`, gives all $T_m$ and both scalar coordinates $L_1,L_2$ on the 180 active source channels. It replays the prior 28-term symbol on **all 372** momentum target coordinates and gives its scalar coordinates $(3{,}717{,}120,-50{,}181{,}120)$ exactly. The [independent pullback audit](../results/direct_splitting_fourform330_d1_20261031/theta8_allsource_theta10_obstruction_pullback_independent_audit.json), SHA-256 `3fce698caa6669cd9dab3f65547e84f48e393d31da963d69b068738eaec70514`, verifies the complete 180-column assembly and exact ranks.

The decisive [exact rowspace certificate](../results/direct_splitting_fourform330_d1_20261031/theta8_exact_selected_lift_scalar_separator.json), SHA-256 `12df3839168f13c95d0aacf2825c5e9df97b089bc2a1818a32d40b9a51546ba9`, expresses **each** $L_i$ as an exact linear combination of 54 selected $D$ rows and six $T$ rows. Each 61-term relation, including $L_i$ itself, is replayed on every active source column. The exact ranks are $64$ for selected $D$, $75$ after adding all 12 $T$ rows, and still $75$ after adding both scalar rows. The [independent exact audit](../results/direct_splitting_fourform330_d1_20261031/theta8_exact_selected_lift_scalar_separator_independent_audit.json), SHA-256 `4a4f4668dfeab06f9bae7163f6922859fe728f7f7eb20bbb9be6143cfe724f9e`, independently reconstructs the relations, checks every active column, and confirms the outer-channel support. These explicit relations, not the modular ranks, are the certificate.

For a source satisfying the first two displayed equations, every selected $D$ row and every $T$ row vanishes, so $L_1=L_2=0$. The [independent scalar-target audit](../results/direct_splitting_fourform330_d1_20261031/theta8_leading_scalar_target_independent_audit.json), SHA-256 `50befc5726d09e88c953edfe0e9146f3ee1021fcd10157c3ac21ed7eb9726a6a`, shows that the invariant scalar target is two-dimensional and these two coordinates detect it completely.

## Invariance and limits

The computation uses Spin(9)-invariant source and correction channels. This is sufficient for arbitrary polynomial source data at fixed $p_0$: the little group Spin(9) is compact, the maps above are equivariant, and averaging a regular solution preserves both equations. If its scalar output were nonzero, averaging would preserve that scalar output. Thus a noninvariant correction cannot evade the invariant obstruction. Averaging is performed only on the finite first-lift coefficients at fixed momentum and introduces no momentum pole.

The theorem does not decide degree-ten or higher **leading** symbols, the full $C_\sigma$ source kernel, intrinsic $\widehat F$ valuations, odd-16 incoming lattices, nonregular momentum dependence, or the existence of any physical off-shell quotient. The previously sealed 28-term zero-momentum symbol remains valid, but this theorem shows it and every other scalar-positive degree-eight symbol fail the first projected-$D$ lift.
