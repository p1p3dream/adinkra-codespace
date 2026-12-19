# P05: The singular non-reversal slot-split chart is finite

Scope: fixed c=0, total and visible rank four, original graph ranks (1,1), augmented ranks (3,3), nonzero aligned middle, and both middle-to-outer responses of rank two. This result concerns the two-dimensional outer plane E over the kernel of the common middle. It treats the aligned singular graph quartic and the case where E is not invariant under reversal J. The reversal-invariant chart is separate.

## Two projective conditions

By the [slot atlas](p05_doublet_carrier_rank4_aligned_slot_split_atlas-20261202.md), E is the sum of a first-slot line [a:b] and last-slot line [c:d]. When E is not reversal-invariant those two lines and their reverses give a decomposition of the full four-amplitude space into E and EJ. The middle-to-outer probe map M on the first side has rank three at the aligned quartic, and the other map is JM. Both images of E have rank two, so their common probe direction is exactly a line. It is obtained by projecting the kernel row k of M to E along EJ and applying M. Clearing the common denominator gives the row

    e = (a z0, b z0, c z1, d z1),
    z0 = k_A0 c - k_A1 d,   z1 = k_D0 a - k_D1 b,
    h = e M.

The omitted denominator is ac - bd, which is nonzero exactly in this chart. Zero-deviation TN rows on the two tensors have exchanged outer maps A and B. A common TN line requires both its responses in span(h). With the two halves N_A and N_B of the kernel of [A B], this requires the bidegree-(2,2) form Q = det([h N_A; h N_B]) to vanish.

A second condition comes from lifting only the transverse row. The graph quartic is coprime to the exceptional transverse-expansion quartic, so the outer projection of the entire visible plane is E and that row may be chosen pure middle. Its middle channel has graph amplitude one and outer probes zero. Hence on each side all its outer probes, including the outer channels, belong to that side's projected probe two-plane. Its two raw middle probes are unknown, but their graph-plus-middle row must satisfy the annihilator of the two projected outer-channel rows of E. The checker uses their cross product; if those rows have rank one the condition just becomes weaker.

Eliminating the invisible pair on each side gives 18 affine equations in 18 unknowns: six TN lift coordinates, four middle entries and eight coefficients in the two probe planes. A TN line supplying h gives a nonzero homogeneous kernel direction, since adding its generator changes the outer probes only inside the two prescribed planes. The coefficient rank is therefore at most 17 at every feasible point. One 18-square augmented minor D is a necessary zero. D has bidegree (6,6): four output-coefficient columns per physical slot are linear in its coordinates, and the two graph-plus-middle annihilator rows each have degree (1,1). No matrix inversion in the slot variables is needed.

## Exact bound including infinity

The three last-slot coefficients of Q never vanish simultaneously as homogeneous forms in the first slot. Their degree-three multiples span all four binary cubics. This is certified by a nonzero 4-minor, 113 modulo the split prime 1049 at the aligned quartic root 16 with i mapping to 426. The homogeneous last-slot resultant of Q and D is a first-slot binary form of degree 24. At first slot [1:1] the exact residue of the resultant is 649 at the same specialization, with both last-slot infinity coefficients retained and nonzero. It is therefore nonzero over the irreducible aligned quartic field, and under every characteristic-zero embedding.

There are at most 24 first-slot points in each graph fibre and at most two last-slot points above each one. Thus the necessary probe atlas has **at most 48 projected pairs per graph root**, including projective infinity. This count can include spurious points or repeated obstructions. It is not an enumeration of physical candidates and not a full six-probe, metric, or core pass.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_aligned_slot_split_singular_finite.py) · [Interpolation data, minor, and resultant receipt](p05_doublet_carrier_rank4_aligned_slot_split_singular_finite-20261202.json).
