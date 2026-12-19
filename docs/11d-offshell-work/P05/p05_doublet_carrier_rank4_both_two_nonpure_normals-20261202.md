# TN-free (2,2), neither pure: the projected normal base is four-dimensional

Scope: the fixed c=0, total and visible rank four, original graph ranks (2,2), common middle rank two, TN-free case, with neither graph-zero probe line pure. This tests the projected graph-plus-middle profile before common TN shifts, the reciprocal scale condition, or metric equations.

Let x and y be the projective four-entry profile normals. On each side the first two normal entries are graph components and the last two are middle components. The latter pair must be nonzero for a non-pure slice. Its annihilator determines the two-entry direction z_i of that slice's middle component. For physical outer slot j, let T_ij be the literal four-square mapping its four coordinates to side i's graph-plus-middle read. The simultaneous profile conditions on this slot are annihilation of T_Lj x and T_Rj y.

## Eliminate both projective response rows

The middle kernel's canonical physical rows are (h_L,0)J and (0,h_R)J, with J the inverse joined middle-to-outer read. For canonical row k, let J_kj be the four-square block mapping its response to slot j. Form

    M_k = [J_k0 T_L0 x, J_k1 T_L1 x, J_k0 T_R0 y, J_k1 T_R1 y].

The profile is exactly h_k M_k=0 with h_k nonzero on both sides. Thus the image in normal space is the common zero locus of det M_L and det M_R in P³×P³, with the inadmissible middle-zero normals removed. Conversely a normal pair here admits nonzero response rows in both kernels; this is a profile pass only. No slot inverse or coordinate patch is used.

The two polynomials have bidegree (2,2). At the split prime 1009, with i=469, each retains 100 terms and their gcd has degree zero. This proves coprimality in characteristic zero: the ring can be localized at the split prime, primitive homogeneous factors can be made integral there, and both reduced products are nonzero, preserving the total degree of each such factor. Their intersection in P³×P³ is a complete intersection of dimension four. It is not a finite response atlas.

## Only lower-dimensional strata can defeat the generic reduction

The checker uses the same split reduction for homogeneous dimension upper bounds. Each graded coefficient map can only lose rank under reduction, so the characteristic-zero Hilbert function is bounded above by the reduced one. The nonzero-pair affine cones have two independent scalar actions; subtract two for the corresponding projective dimension.

| Exceptional profile condition | Projective dimension at most |
| --- | ---: |
| Either response matrix M_k has rank at most two | 2 on each side |
| Either normal has zero middle part | 2 on each side |
| The two slot constraints T_Lj x and T_Rj y are dependent | 3 in each slot |

Consequently every four-dimensional component has a dense open part with both response matrices of rank three, both normals non-pure, and two independent constraints on each physical slot. On that open part each response row is recovered up to scale from its one-dimensional left kernel. The allowed full physical outer projection is contained in the sum of the two slot kernels of dimension two each. Modulo the two-dimensional E this leaves at most two physical outer coordinates per transverse middle generator. The exceptional normal loci are not excluded: the response fibres can expand there and must be retained.

Next apply the [shared TN and reciprocal scale test](p05_doublet_carrier_rank4_both_two_slice_join-20261202.md) on this base, using the recovered response rows where their kernels are lines, and full kernel coordinates on the smaller loci. This note proves no decision about that test, transverse closure or the shared metric.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_normals.py) · [Dimension receipt](p05_doublet_carrier_rank4_both_two_nonpure_normals-20261202.json).
