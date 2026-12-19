# P05: The four reciprocal rank-one profiles do not admit non-pure lifts

Scope: fixed c=0, total and visible rank four, original graph ranks (1,1), augmented ranks (3,3), aligned nonzero middle, and both middle-to-outer response ranks two. The physical outer plane E is reciprocal and its projected graph-plus-middle profile has rank one. The fully pure slices were separately excluded by the shared core. This note excludes all lifts with at least one non-pure full slice without using that core proof.

On E, rank one means the two middle rows factor through the original scalar graph. The exact projective equations give the two interior quadratic roots and the two opposite axes from the [four-point atlas](p05_doublet_carrier_rank4_aligned_outer_two_atlas-20261202.md), with no graph infinity. Reusing these projected equations does not impose purity on the full slices. The checker verifies the characteristic-zero profile identities on the four frames.

On both sides the graph-zero probe slice projects isomorphically to the common outer probe plane R. The shared TN middle row vanishes, and the two TN outer responses are exchanged between sides. If they span R then the middle maps of both graph-zero slices are zero. Any non-pure full lift therefore has a shared pure-outer line h in R. In the reciprocal basis R0,R1 write h = alpha R0 + beta R1 and take its annihilator l with l(R0) = -beta and l(R1) = alpha. Let w_L and w_R be the two middle-slope vectors, so the graph-zero middle responses on the projected slot sources are w_i times l of their outer responses. One slope can be zero. No relation such as alpha^2 = beta^2 is assumed.

## No transverse outer expansion

Choose the transverse row with pure physical middle projection. Its middle-channel graph amplitude is one and its outer probes vanish. Thus every raw outer response lies in R. Compare first-left with last-right and last-left with first-right on the two projected slot rows. The TN lift terms cancel exactly and the physical outer baseline after eliminating invisibles is zero. Modulo R the remaining two row equations for each paired channel are

    -beta (w_L D_L) - alpha (w_R D_R) = 0,
     alpha (w_L D_L) + beta (w_R D_R) = 0.

The joined map of the two invisible returns to the two outer quotients is injective on each side, at each graph point. If alpha^2 differs from beta^2, both middle-slope vectors vanish. If alpha equals plus or minus beta, the required h = R0 plus or minus R1 fails the TN line determinant on all four points. This forces two pure slices, which are already closed.

## Possible transverse outer expansion

The [slot atlas](p05_doublet_carrier_rank4_aligned_slot_split_atlas-20261202.md) confines an extra outer direction to one physical slot at these same four graph points. For either slot fix a complement w to its line in E. After subtracting lifted rows of E, the fourth row has normalized physical middle and extra outer z w, with z nonzero. Its middle-channel outer probes are z b_i. They provide the graph offset for the outer response on side i.

In the active outer channel the middle-probe residual of that row, after subtracting the graph-normalized profile from E, is z times a fixed two-vector s_i. The checker verifies s_i is nonzero on both sides at every graph point and both choices of slot. The rank-two cap on projection to graph plus middle then forces each middle-slope vector w_i into span(s_i). Write w_i = k_i s_i, allowing k_i = 0.

Apply the same paired differences on the projected rows of E, now subtracting their graph offsets z b_i. Relax alpha k_L, beta k_L, alpha k_R, beta k_R as independent four scalars. The resulting eight homogeneous equations act on them and z. The selected five-square minor is nonzero for every expanding-slot case:

| Graph factor | First-slot expansion | Last-slot expansion |
|---|---:|---:|
| Quadratic, both embeddings | 580 | 268 |
| Rational root -5267/19433 | 928 | 500 |
| Rational root 17007/5275 | 403 | 115 |

The residues are modulo the good split prime 1009 with i mapping to 469. The same exact specialization certifies injectivity and the TN signed exclusions above. The minors are nonzero elements of their graph fields, not samples of free lift parameters. Hence z cannot be nonzero, even in the relaxed system.

Together with the [rank-two projected profile exclusion](p05_doublet_carrier_rank4_aligned_reversal_nonpure_lift_no-20261202.md) and the pure-slice core closure, this eliminates the **entire reciprocal slot-split chart** with response ranks (2,2). Within outer rank two and original graphs (1,1), the singular non-reversal slot-split chart remains separate.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_aligned_reversal_pure_profile_nonpure_no.py) · [Injection and expansion minors](p05_doublet_carrier_rank4_aligned_reversal_pure_profile_nonpure_no-20261202.json).
