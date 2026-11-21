# Strict fourform330: the theta10 j4 scalar fails a necessary first-lift gate

## Statement

For the strict fourform330 parent constrained by $P_{320}D A_4=0$, every regular local first momentum lift of a Spin9-invariant theta10-leading source has zero $j=4$ $L_{330}$ scalar head. The proof uses 16 selected physical theta11 target masks at radical degree $j=6$, rather than the full $j=6$ target. It includes **all** 42 source directions compatible with the earlier $j\leq5$ equations, **all** 82 correction variations preserving those equations, and every invariant $k=7$ theta12 correction in the selected target rows.

This is a necessary first-lift obstruction, not an exclusion of the scalar heads at $j=5,6,7,8$, higher-leading sources, pole or nonregular corrections, $C_\sigma$, the intrinsic $\widehat F$ lattice, the physical quotient, or off-shell closure.

## Exact certificate

The earlier exact all-row solve leaves 42 invariant theta10 source relations after the theta11 $j\leq5$ first-lift equations. Its theta12 correction map has an 82-dimensional nullspace. Choose 16 physical $j=6$ masks obtained from the first four $j=5$ type-16 exterior pivots, and contract the $W_{320}$ output with highest type-16 covector copy 0 minus copy 2. The resulting 32 real/imaginary target rows give rank three on the eight prior correction-null directions that can meet these rows. Joining all 42 source residuals raises the rank to ten. The five real $j=4$ scalar coordinate rows add **no** rank, and their five imaginary coordinate rows vanish identically.

More explicitly, five rational target covectors $\lambda_i$, each supported on the same ten selected target rows

$$
0,2,4,6,8,10,12,14,16,20,
$$

annihilate every prior correction-null direction and pull back exactly to the five $j=4$ scalar rows on **all 42** source relations. This gives 40 exact null annihilations and 210 exact scalar pullback equalities. A separate preadjoint identity shows that the chosen $W_{320}$ covector difference annihilates every $k=7\to j=6$ correction, across all four external branches $36,84_+,84_-,126$, before any exterior highest projection. Corrections with $k\geq8$ cannot reach $j=6$ by the graded derivative support rule. Hence the dual identities remain valid for every possible invariant first correction at this grade.

If $z$ is an invariant source admitting a regular first lift, its earlier $j\leq5$ equations put $z$ in the exact 42-dimensional space. The 16 necessary $j=6$ rows then force $\lambda_iR(z)=L_i(z)=0$ for each of the five real scalar coordinates; the imaginary coordinates are already zero. A noninvariant correction to an invariant source would average over Spin9 to an invariant correction, so restricting the correction search to invariant channels does not weaken this necessary obstruction.

## Evidence

- [Exact 42-dimensional prior kernel](direct-splitting-fourform330-320-theta10-j4-j8-scalar-necessary-kernel-20261101.md), SHA `f68082aac67439324f25cebc6c2e3dc055105568e6b6e4b90c69578fec737865`; [independent full-row audit](../results/direct_splitting_fourform330_d1_20261031/theta12_full_j5_exact_kernel_independent_binder_v1.json), SHA `b0610f123e95d075658ecee1331d0f6cc6657f83dcd9f7dc1f2bb57e99c8c2e9`.
- [Whole-42 selected $j=6$ response join](../results/direct_splitting_fourform330_d1_20261031/theta12_j6_all42_selected_join_v1.json), SHA `fd29b9f15167c747a3aa248aa2bc832738b5694f249b7c872b07acd99a4565e4`; [independent exact reassembly](../results/direct_splitting_fourform330_d1_20261031/theta12_j6_all42_selected_independent_v1.json), SHA `35f323074dc4ffd7c16adede2b446045123493cee2fba0cfea0a21cd55362ae1`.
- [Five portable rational target duals](../results/direct_splitting_fourform330_d1_20261031/theta12_j6_all42_j4_duals_v1.json), SHA `a97f56804631fc7472eb24608b096352cd089166328bfffc869c599608130d0c`; [independent dual, mutation and physical-control replay](../results/direct_splitting_fourform330_d1_20261031/theta12_j6_all42_j4_duals_independent_v1.json), SHA `aa86c5b093a5a5103ce30950e9275b73781a1941b24f2c21bb91677cbc116ff9`.
- [Independent universal $k=7$ preadjoint annihilation](../results/direct_splitting_fourform330_d1_20261031/theta12_k7_preadjoint_radical_identity_independent_v1.json), SHA `6a667b0e9670f556e24b4de08622311dc9724a7e5037e138e649cbd15db2adaa`, with nonzero active-beta and mutation controls. The [independent selected physical canary](../results/direct_splitting_fourform330_d1_20261031/theta12_j6_guided_expanded_independent_v1.json), SHA `302bb0dd7275f15d0500eeb38e76e72835fb67a9850e3b80926ea220a5c28a6e`, rebuilds an original Hodge/R-J/projected-action cell $-7744$.

The earlier six-mask screen had only rank three on a displayed five-dimensional scalar-positive plane and did not prove this theorem. The 16-mask full-42 calculation and five exact target duals close that gap within the stated necessary category.
