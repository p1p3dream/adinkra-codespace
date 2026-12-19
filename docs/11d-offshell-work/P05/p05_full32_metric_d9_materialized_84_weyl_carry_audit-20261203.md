# Natural 84-row carry, literal substitution verified

On the final functional modulo 65521, direct Weyl 41000 copy 1 gives (s_1=24245) and the old 40000 lower pivot gives (m=45837). Hence
[
z=24245-7797-28085cdot45837=40911pmod {65521}.
]
The natural determinant is **52470** and the new coefficient is **7187**, with (7187z=34630). Copy 1 uses the 16 saved left dots, with unchanged packet digest and native right norm 43241. Its uncut literal right check agrees with the factored projection. The 40000 fold had no cached supported cells; the read was just the 38-cell weighted complement, under 33,635 moves, with native norm 4125.

The materialized carry verifies the determinant on the literal 84-column matrix and the target substitution on **every natural row 0 through 83**. It adds the two full-quadric 41000 copies and direct 41000 copy 1 to the old carry in that order. Their coefficients in the common witness are **27552, 14650, 7187**. The exact highest-kernel lifts and all frozen top/gauge normalizations are unchanged. This is a characteristic-zero certificate for the selected observations, not for the entire source.

The old and new direct lower complements use the fresh singleton directions through 82 and reconstruct row 83 from the sealed weighted read. The new direct upper uses 40 uncached directions and reconstructs two coordinates from its two measured upper weights. Neither old upper column nor a closed weighted fold was replayed. Both shared forward attempts for the full-quadric literal prefix hit the unchanged work cap before yielding a literal. The successful continuation used the **39 fresh disjoint natural rows 42 through 80**, both right copies sharing one transpose per row. It used 75,578,628 moves summed across disjoint transactions, with a largest transaction of **2,870,777**. The last three literal responses follow from the three archived folds. Independent arithmetic reconstructs the full matrix from these entries and checks all 84 target values.

[Folded direct result](p05_full32_metric_d9_genuine_panel83_weyl_direct_tail-20261203.json) · [Literal carry](p05_full32_metric_d9_materialized_84_weyl_carry_literal-20261203.json) · [Independent matrix audit](p05_full32_metric_d9_materialized_84_weyl_carry_audit-20261203.json) · [First forward blocker](p05_full32_metric_d9_materialized_84_weyl_carry-20261203.json) · [Compact-tail blocker](p05_full32_metric_d9_materialized_84_weyl_carry_compact_tail-20261203.json).
