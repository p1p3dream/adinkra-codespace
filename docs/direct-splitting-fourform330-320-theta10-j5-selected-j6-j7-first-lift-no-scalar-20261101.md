# Strict fourform330: the theta10 j5 scalar fails a necessary first-lift gate

## Statement

For the strict fourform330 parent with constraint $P_{320}D A_4=0$, every regular local first momentum lift of a Spin9-invariant theta10-leading source has zero $j=5$ $L_{330}$ scalar head. This is proved on selected physical theta11 $j=6,7$ target rows. Vanishing on these necessary rows is required for a full lift, but the rows do not establish a full lift for any remaining source.

The result does not exclude scalar heads at $j=6,7,8$, higher theta-leading sources, other parent constraints, poles or nonregular corrections, generic-null $C_\sigma$ or intrinsic $\widehat F$ survival, the physical quotient, or off-shell closure.

## Exact certificate

The [prior complete $j\leq5$ solve](direct-splitting-fourform330-320-theta10-j4-j8-scalar-necessary-kernel-20261101.md) leaves 42 invariant theta10 leading-source relations. The selected target consists of 89 invariant $j=6$ channels and 44 physical $j=7$ masks, with real and imaginary parts giving 266 exact rows. The complete nuisance family on these rows comprises 39 prior correction-null variations and both 47-copy $k=7$ branches $84_+$ and $84_-$, 133 columns in all. The other $k=7$ branches and the $k=8$ contribution to these selected $j=7$ rows vanish preadjointly. Higher $k$ cannot reach the selected grades.

The nuisance matrix has rational rank 76. Joining all 42 source-response columns gives rank 80, so the selected necessary source space has dimension 38. The four real $j=5$ scalar coordinates have rank two on the 42-dimensional prior source space. Coordinates 14 and 16 detect that rank; appending them to the coupled matrix leaves rank 80. Their imaginary rows vanish. Two explicit target-side integer duals, each supported on 80 selected rows, annihilate **all 133 nuisance columns** and pull back to the two scalar detector rows on **all 42 source relations**. Thus every source admitting a regular first lift has zero $j=5$ scalar head.

The same $k=7$ highest-vector normalization is used in both target grades. An independently rebuilt original-forward $84_-$ source gives $+7392$ on a selected $j=6$ cell, whereas the paired $84_+$ response is zero; a one-record mutation is nonzero. The $84_+$ branch is structurally zero on the selected rows before highest projection, despite earlier allocated but empty query buckets. A $W_{320}$ sign mutation produces a nonzero $84_+$ response. A separate preadjoint check shows $k=8$ corrections vanish on all 44 selected $j=7$ masks, with a mutation control.

At fixed null momentum, Spin9 averaging turns any correction of an invariant source into an invariant correction without changing the equation. Consequently the invariant-channel obstruction also applies to arbitrary regular local corrections. It does not apply to singular or nonanalytic momentum dependence.

## Evidence and supersession

- [Corrected complete-nuisance exact certificate](../results/direct_splitting_fourform330_d1_20261031/theta12_j6_j7_full42_joint_v2.json), SHA `2fbea7a91b164a01482f40254922027aacb4cb23dfdfa4f76546660dd0f18896`; [independent 266-row, 133-column reassembly and dual audit](../results/direct_splitting_fourform330_d1_20261031/theta12_j6_j7_full42_joint_independent_v2.json), SHA `8ab45490e62b79e6a24420ca381bfbab0159df115b8d8f37638eaf10ead341c3`.
- [Independent prior 42-dimensional source audit](../results/direct_splitting_fourform330_d1_20261031/theta12_full_j5_exact_kernel_independent_binder_v1.json), SHA `b0610f123e95d075658ecee1331d0f6cc6657f83dcd9f7dc1f2bb57e99c8c2e9`.
- [Independent $84_+$ structural-zero and sign-mutation audit](../results/direct_splitting_fourform330_d1_20261031/theta12_j6_j7_k7_84p_support_independent_v1.json), SHA `470ef99026741133de58357aaa74ababb249074d2f14cb2a919502dd4f15391a`; [original-forward paired $84$ physical canary](../results/direct_splitting_fourform330_d1_20261031/theta12_k7_84_pair_forward_selected_canary_v1.json), SHA `2ed4d81e2d5ed34a0862696a9eb4f17ca3a16d6b83b7d7b6b054d17af1883ccb`.
- [Independent $k=8$ selected-row preadjoint zero and mutation](../results/direct_splitting_fourform330_d1_20261031/theta12_k8_j7_selected_preadjoint_zero_independent_v1.json), SHA `f0a079bdf02349ecdc64120ef11bc9b446948dc55ed3de1d667b86d5a529b3e9`.
- [Versioned omission warning](../results/direct_splitting_fourform330_d1_20261031/theta12_j6_j7_k7_84p_omission_invalidation_v1.json), SHA `e33e64b73be946709b7a879e509a2f5a8bdd5e03b6de305f45adf48b2de371cb`. Earlier fixed-two and whole-42 v1 dual receipts omitted the $k=7/84_+$ nuisance branch and must not be cited as complete-correction certificates. The corrected v2 calculation above replaces them.
