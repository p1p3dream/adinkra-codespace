# Strict fourform330: the theta10 j3 scalar cannot pass the first lift

## Statement

For the strict fourform330 parent with the gamma-traceless vector-spinor constraint $P_{320}D A_4=0$, consider a regular local first momentum lift of a Spin9-invariant theta10-leading source at the fixed null frame. In the complete invariant theta11 target through radical degree $j=5$, every such lift has zero $j=3$ $L_{330}$ scalar head.

This is a necessary first-lift obstruction, not a statement about the other theta10 scalar grades, higher-leading sources, $C_\sigma$, the intrinsic $\widehat F$ lattice, the physical quotient, or off-shell closure. Pole or nonregular corrections are outside the category.

## Exact certificate

The complete theta10 source inventory has 650 invariant channels. Its zero-momentum projected symbol kernel has dimension 53. The exact $j=0,1,2,3$ first-lift equations leave 50 lower-compatible source relations. The correction map through $j=5$ has 633 invariant theta12 columns, with 249 in $k\leq4$, 183 in $k=5$, and 201 in $k=6$. The complete invariant target through $j=5$ has 1,200 real rows, including 452 in $j=5$.

Write $M$ for the 1,200-by-633 correction map, $R$ for the 1,200-by-50 source residual, and $L_1,L_2$ for the two real $j=3$ scalar coordinate rows. Two explicit rational target covectors $\lambda_1,\lambda_2$, each supported on 199 target rows, satisfy exactly

$$
\lambda_i M=0,\qquad \lambda_i R=L_i\quad(i=1,2).
$$

All 633 correction annihilations and all 50 source pullbacks were checked for each covector. The two imaginary scalar component rows are identically zero on all 50 relations. The two displayed scalar rows are independent: their minor on relation columns 10 and 11 is $35362710831753068544/52018441$. The independently audited Spin9 target has precisely two $j=3$ scalar singlets, with nondegenerate physical pivots. Hence any exact solution of $Mc+Rz=0$ has $L_1(z)=L_2(z)=0$.

An invariant source with a noninvariant correction would also have an invariant correction by Spin9 averaging, since the fixed-frame equations are equivariant and linear. Thus restricting the correction search to invariant channels does not weaken this necessary obstruction for invariant leading sources.

## Evidence and error control

- [Exact rational dual binder](../results/direct_splitting_fourform330_d1_20261031/theta12_full_j5_exact_dual_binder_v3.json), SHA 3460afc704bbae78eb7216a3ebbd41360927d0576c90d26b0d6bba739a571246: 1,366 exact response checks, the two 199-row covectors, rank-two scalar minor, and a one-entry mutation.
- [Independent exact sector and dual replay](../results/direct_splitting_fourform330_d1_20261031/theta12_full_j5_exact_dual_independent_v1.json), SHA cc96946a6b15cc9408f5bf349ddf6d685661bccdada53092aa2b419678f1027c: reassembles the selected rational matrix and right-hand side from original sector receipts, then verifies both dual identities and mutation.
- [Independent target scalar completeness](../results/direct_splitting_fourform330_d1_20261031/theta10_j3_scalar_target_independent_audit.json), SHA 8c12f031a235f038a2b4c3fa4794f69d0094132ef085456a2a7dc6b38bde15c8: Spin9 multiplicity two and physical pivot nondegeneracy.
- [Corrected modular assembly audit](../results/direct_splitting_fourform330_d1_20261031/theta12_full_j5_mod_gate_independent_v1.json), SHA 539793c6ed8697023af6820d0230da45257fdc0dc07af4fe31dfa4983af649c6: independently checks all 633 corrected mixed columns and 50 source/scalar pullbacks. Its ranks 551, 559, 559 modulo 65,521 are diagnostics only; the rational duals provide the characteristic-zero conclusion.
- [Original-forward physical canary](../results/direct_splitting_fourform330_d1_20261031/theta12_direct_k6_84n_copy0_j5_16_independent_v1.json), SHA 38e6559c3cb165f5e0c2204e190f17e2d6de9d8a6057d4c6ca8fb2fa4ea17007: 6,066,272 Hodge-paired source records reproduce all 96 target coordinates for one nontrivial $k=6$ channel.

The earlier full-$j=5$ modular v1/v2 receipts are invalid. They combined separately normalized $k=5$ modular $j=4$ prefixes with unscaled exact $j=5$ rows. The [immutable invalidation receipt](../results/direct_splitting_fourform330_d1_20261031/theta12_full_j5_mod_gate_v1_v2_invalidated.json), SHA a008fa5e23daf588034cb8267c44b53a15b4786410ffc4bbf2987a6ca7ac2577, records the exact countercheck. The v3 assembly rebuilds the entire $k=5$ prefix in the same rational normalization as its $j=5$ rows.

## Open boundary

On the one-prime necessary $j=0,\ldots,5$ kernel, the remaining $j=4,\ldots,8$ scalar map has modular rank 11, with grade ranks 5, 2, 2, 1, 1. This is only [visibility triage](../results/direct_splitting_fourform330_d1_20261031/theta12_j5_survivor_scalar_mod_v1.json), not a characteristic-zero surviving lift. A new target quotient or a structural propagation identity is needed before drawing a conclusion about these grades.
