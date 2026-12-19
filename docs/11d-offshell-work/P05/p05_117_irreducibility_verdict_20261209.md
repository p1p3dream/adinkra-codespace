# Standalone 117: what is irreducible?

There are distinct yes/no questions. A rank bound on a matrix of necessary pole equations does not answer any of them by itself.

| Object and meaning | Result | Reason |
|---|---|---|
| Specific generic field carrier, over the rational norm field, all 32 charges and connected generic little group | **Simple, not absolutely simple** | The cyclic copy has one copy of each of two conjugate geometric types, neither defined separately over the rational field. [Original certificate](p05_full32_standalone_117_irreducible_wave_carrier-20261205.md) |
| Prolonged matched field-and-equation pair, invariant saturated subpairs | **Irreducible in this category** | On the generic norm shell an invariant subpair has zero or full generic rank. Matching couples the two choices. Saturation and torsion-freeness force equality everywhere, including at zero. [Proof](p05_117_matched_saturated_irreducibility_20261209.md) |
| Same pair, arbitrary coherent invariant subpairs | **Not simple** | Multiplication by the invariant norm parameter gives a proper invariant subpair. |
| Actual gauge-quotiented wave on the punctured null orbit, with all charges | **Simple** | The active Clifford algebra acts as the full matrix algebra on the 256-state fibre. [Punctured comparison](p05_full32_standalone_117_punctured_null_review-20261208.md) |
| Prolonged field carrier required to be simple at every momentum | **False at zero** | There the charges generate a nilpotent ideal, and both parities survive in the fibre. A nonzero charge image is a proper invariant subspace; if all charges vanish either parity works. |
| Ordinary zero-momentum fibre of the actual matched cokernel | **Reducible but indecomposable** for rotations and charges together | In each possible tower pattern a sink gives a proper invariant summand. The connected charge graph forces every equivariant idempotent to be zero or one. [Proof and limits](p05_117_wave_vertex_charge_filtration_20261209.md) |

The zero-momentum fibre above is **not** the result of first setting all momenta to zero in the field/gauge complex and then taking cohomology.

**Vertex comparison:** The [completed fifteenth pole test](p05_117_fifteenth_pole_minor_20261209.md) gives determinant 41493 modulo 65521. Under the common-reduction and matched-lift identifications, the image is proper at zero. The precise missing tower components beyond the bottom 330 and a kinetic realization are undetermined. The [bottom four-form criterion](p05_117_fourform_generates_matched_wave_20261209.md) explains why absence of that one representation implies a proper image.

**Earlier rank-14 checkpoint (superseded):** the [fixed combination](p05_117_c35_five_row_prefix_20261209/thirteen-row-update.json) cancels the first 13 retained positions modulo 65521. On the new site it gives 841. The [audited 14-by-14 minor](p05_117_rank_fourteen_pole_obstruction_20261209.md) is 35600 modulo 65521, so the characteristic-zero kernel of these necessary conditions on the 15 directions has dimension at most one. A [separate degree-seven source](p05_117_remaining_D7_source_20261209/README.md) is available for testing the remaining direction. Its source independence is not a fifteenth physical pole condition.

[Lean checks](p05_117_saturated_lean_20261209/README.md) cover the saturation, threshold and finite charge-graph implications with their premises explicit. They are not a mechanization of the entire physical construction.

**Final source reconciliation.** The [e7 through e12 audit](p05_117_remaining_D7_source_20261209/held-out-test/reduction/final-handoff.md) closes the last source assignment without changing the rank or the identifications above. Applying the [existing tower bound](p05_117_wave_vertex_charge_filtration_20261209.md) to the proper image gives t84 ≥ 1 and dim(C/𝔪C) ≥ 5555. Equality would mean the bottom 330 is the entire defect; it has not been established.

**Subsequent spinor classification.** The [separate forty-column test](p05_117_bottom_spinor1408_exclusion_20261209.md) excludes the bottom 1408 as well, under the documented characteristic-zero matched-lift identifications. The full determinant is 4003 modulo 65521, independently verified on the literal matrix. Thus the bottom 330 is not the entire defect, and the generator lower bound is now 14387. The bottom 1144 and the full tower thresholds remain undecided. This refinement does not change the irreducibility distinctions in the table above.

**Subsequent Weyl classification.** The [independently audited bottom-1144 exclusion](p05_117_bottom_weyl1144_exclusion_20261209.md) supersedes the open 1144 status above. All three bottom summands are absent under the documented matched-lift assumptions; the defect dimension is at least 2882 and the generator-fibre dimension at least 20393. The higher tower thresholds remain open.

**First-excited classification.** The [3003 exclusion and separate upper bound](p05_117_first_excited_84_exclusion_20261209.md) give at least 5885 missing rotation dimensions at zero and 2≤t84≤9 under the stated assumptions. These results do not alter the simplicity distinctions above.
