# Direct field check of the saved spinor second homotopy

This check supplements the [saved pair-coherence certificate](p05_full32_cartan_scalar_spinor_pair_coherence-20261203.md). The field identity \(dG_e=F_e\) was checked by direct substitution, independently of the argument by torsion-free cancellation. The original first and second homotopies were not changed.

The verifier binds the saved \(G_s,G_e\) and both coefficients of the antisymmetric field homotopy. For the parameter identity at null it checks all 16 active lambda coefficients and each of the 16 radical coefficients; the latter vanish because the radical wedge acts on top degree. For the field identity it builds the literal \(fK-R_iH_j-R_jH_i+H_iQ_j+H_jQ_i\) on every spinor input and throughout the symmetric pair tensor. Its three normal coefficient supports are 50,204, 106,645, and zero. The corresponding coefficients of \(dG_e\) agree exactly.

This covers the scalar, 9 and 126 simultaneously. It does not rerun or extend the [enlarged pinned pullback gauge audit](p05_full32_cartan_enlarged_pullback_audit-20261203.md).

[Receipt](p05_full32_cartan_scalar_spinor_pair_direct_field-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_scalar_spinor_pair_direct_field.py).
