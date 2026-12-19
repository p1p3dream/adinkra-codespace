# Neither-pure (2,2): eight joined-graph boundary residues remain

Scope: fixed c=0, total and visible rank four, TN-free neither-pure normal pairs with rational reduction at the split prime 13. This addresses the 4,171 joined-graph pivot drops left by the [regular residue test](p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue-20261202.md) and [axis deformation obstruction](p05_doublet_carrier_rank4_both_two_nonpure_axis_deformation-20261202.md). Both response matrices must still have rank three on reduction and each normal must have nonzero middle part. There is no claim over the other response pivots or residue fields.

## Keep the offsets rather than invert the graph join

Write Gamma_L,Gamma_R for two independent 2×4 graph offsets and w=(s_L,t_L,s_R,t_R). Keep all 20 entries as homogeneous unknowns. The linear test consists of the 16 entries of

    G_L Gamma_L + Y_L − G_R Gamma_R − Y_R,

four common TN kernel constraints on the left target, and the eight outer normals on the two pinned transverse rows. This 28×20 matrix uses only the normal and response pivots, not an inverse of the graph join. The last nonlinear comparisons use the homogeneous quadratics from the pinned transverse test, with normalizing product p=s_L t_L=s_R t_R.

Projectivizing the full 20-vector is essential. A characteristic-zero solution near a joined-graph rank drop can have offsets of greater magnitude than all four scales. Its reduction can therefore have w=0 while its offsets remain nonzero, even if the original lift has four nonzero scales. These offset-only reductions are not lifted scale vectors.

All 4,171 previously untested joined graphs have rank exactly three on reduction. In 3,863 cases the full matrix has a unit 20-minor. This excludes even projective limits with unbounded relative offsets. Each of the remaining 308 kernels is a line: 176 are offset-only and 132 have nonzero amplitudes but zero product. All pass the bare closed quadratic conditions at the residue and require an additional local argument.

## Absorb a response-parallel offset without losing a candidate

On a selected side i, use a unit entry of h_i to decompose Gamma_i as

    Gamma_i = bar Gamma_i + alpha_i h_i,

where the selected column of bar Gamma_i vanishes. The response-parallel term adds a multiple of the canonical H row e_i to each pinned outer row, so it contributes zero to its four outer normals. Its only remaining appearance in the linear test is through

    rho_i = G_i alpha_i + s_i a_i,

where a_i is the normalized middle column on H. Replace rho_i by a free four-entry column. This is a relaxation: the actual solution maps into it, the two alpha entries and s_i disappear, and t_i is retained. For one selected side the matrix has 21 columns. A unit 21-minor rules out a regular lift without an assumption on the valuations of s_i or of either graph offset.

This disposes of 300 of the 308 lines: 172 single-sided offset-only residues and 128 single-amplitude residues. The proof uses the actual larger linear relaxation, not a rejection based on zero scales in the residue.

For the final eight lines, both individual graphs have rank two, their join has rank three, both side profiles have rank three and the two responses agree. Four lines are offset-only on both sides; four have two nonzero amplitudes and zero product. Absorbing both response-parallel offsets yields rank 21 on 22 columns in all eight cases. The receipt records each line and its pivots. This does not exclude a nonzero-scale deformation of those lines; it identifies the remaining common-response obstruction to this method.

Thus **4,163 of 4,171** joined-graph rank-three rational residues are now excluded as reductions of regular transverse lifts. The eight common-response lines, response-rank drops, zero normal middle reductions and non-rational residue fields remain open. No new H witness with a transverse lift is claimed. No metric fit was used.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_join_drop.py) · [Graph-rank-drop receipt](p05_doublet_carrier_rank4_both_two_nonpure_join_drop-20261202.json).
