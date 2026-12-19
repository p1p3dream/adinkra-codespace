# Neither-pure (2,2): the amplitude axes detect side-profile rank drop

Scope: the TN-free neither-pure chart with both response matrices of rank three and the joined graph T=[G_L G_R] invertible. This identifies the zero-product axes of the closed polynomial test. It does not assume that an axis has a nonzero-scale deformation.

## An exact characterization when the response lines differ

Consider the pure left amplitude axis (s_L,t_L,s_R,t_R)=(1,0,0,0); the right axis follows by exchange. Write the projected graph-plus-middle table as [G_L M_L] and let a_L=M_L k_L be its normalized middle column. The normal has nonzero middle part, so the two middle columns modulo im G_L are multiples of this column.

At the axis the two scale-dependent targets on H are a_L h_L and zero. Since T is invertible, both solved graph offsets have rows proportional to h_L:

    Gamma_L = g_L h_L,     Gamma_R = g_R h_L.

Here g_i are two-entry coefficient columns, not new graph inputs. The right coefficient column g_R vanishes exactly when a_L lies in im G_L, equivalently when the active side's projected graph-plus-middle table has rank two.

**Rank-two active table.** Then the common H target O vanishes. After pinning the transverse row, its physical outer part is a multiple of the existing canonical row e_L=(h_L,0)J, because the right offset is zero. All outer normal equations hold. On that row the left outer quadratic target is also zero, since its a_L term cancels against the graph offset, and the right target is zero. The prescribed-middle baseline terms carry the common product p=0 and vanish in the cleared equations. Thus the axis automatically solves the closed linear and quadratic tests, but cannot normalize.

**Rank-three active table.** Here g_R is nonzero. As m varies the pinned physical outer rows are combinations of e_L and v=(0,h_L)J, with the coefficient of v a nonzero linear functional because the actual right middle coframe is invertible. The four outer profile equations already hold on e_L. For them to hold on all pinned rows they must also hold on v. The right response matrix has a one-dimensional left kernel, so h_L must be proportional to h_R. Additionally O is nonzero, with both channel output rows proportional to h_L. The common TN condition then forces det([h_L N0; h_L N2])=0 for the two halves N0,N2 of its right-kernel frame. These are necessary in the shared-response rank-three axis case, not asserted sufficient.

Consequently, for distinct response lines the active rank-two condition is exactly what produces the pure-amplitude axis in the closed regular test. This is an identity of the actual tables, not a pattern extrapolated from residue samples.

## The entire observed rational boundary has this rank-drop explanation

An independent enumeration using the two literal profile determinants, the response kernels and the side-profile ranks reproduces the 3,176 axis index digest from the [transverse residue screen](p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue-20261202.md) without assembling its common-scale matrix. Every axis has active side-profile rank two, partner profile rank three, and distinct response lines. The 42,941 good-pivot pairs with both side profiles of rank three (including 147 with a common response line) contain neither a nonzero-scale candidate nor a closed scale boundary in that screen.

It follows that any regular characteristic-zero transverse lift specializing to a rational normal pair at this prime with good response and joined-graph pivots must specialize to an active side-profile rank drop, even if its scale product is not a unit. This is stronger than excluding only unit-scale residues. It is not an exclusion of a rank-three complex profile that degenerates on reduction, and it does not classify non-rational residues or the remaining bad pivots. The next local test is a deformation away from the identified rank-two axis family, not another nonzero-residue search.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_axis_profile.py) · [Rank-characterization receipt](p05_doublet_carrier_rank4_both_two_nonpure_axis_profile-20261202.json).
