# P05: Fixed-return \(c=0\) tensor caps force \(\operatorname{rank}H_{33}\ge4\)

For the fixed pure-time \(W\) returns with the \(c=0\) rank-nine tensor caps, **no \(H_{33}\) of rank at most three is possible**. This is a bound on one fixed construction and roster. It is not a tensor factorization at rank four, an exclusion for another roster, or a statement of irreducibility.

## Visible rank three

The two literal mismatch ranks exhaust the following cases.

| Original mismatches | Exact closure |
|---|---|
| \((2,2)\) | [Joint pencil rank floor eight](p05_doublet_carrier_rank3_joint_outer_no-20261202.md) |
| \((2,0),(0,2),(2,1),(1,2)\) | [Independently audited partner-line exclusion](p05_doublet_carrier_rank3_partner_line_audit-20261202.md) |
| \((0,0)\) | [Full six-probe obstruction, all core ranks](p05_doublet_carrier_rank3_double_zero_closed-20261202.md) |
| \((0,1),(1,0)\) | [Mixed mismatch probe rank obstruction](p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.md) |
| \((1,1)\), common middle zero | [All eight visible lifts excluded](p05_doublet_carrier_rank3_middle_zero_lift_no-20261202.md) |
| \((1,1)\), aligned nonzero middle | Over the kernel of the common middle covector, outer rank zero violates the [TN two-plane bound](p05_doublet_carrier_rank3_one_side_tn_intersection-20261202.md); outer rank one is [excluded for both probe signs](six-rank-three-signed-outer-middle-no-20261202.md); outer rank two is [excluded by a unit minor at all four aligned roots](p05_doublet_carrier_rank3_nonzero_middle_outer_two_no-20261202.md). |

The signed outer-rank-one receipt was replayed byte for byte. Its graph multiplier equation uses the raw outer-channel middle-probe entries, not an equality of physical invisible rows. The two proof branches for the final chart are complementary and cover the allowed core ranks without assuming either original side saturated.

## Full rank versus visible rank

Let \(V=H_{33}[\mathrm{vis},\mathrm{vis}]\) and \(B=H_{33}[\mathrm{vis},\mathrm{inv}]\) in the literal 16+4 split. If \(r=\operatorname{rank}V\) and \(e\) is the dimension of the image of \(B\) in the cokernel of \(V\), Hermitian congruence gives
\[
 \operatorname{rank}H_{33}=r+2e+\operatorname{rank}D_{\rm red},
\]
where \(D_{\rm red}\) is the residual complementary Schur restriction. In particular, if \(\operatorname{rank}H_{33}\le3\) and \(r=2\), then \(e=0\): all visible-invisible columns are supported in the rank-two visible range. The [rank-two outer-zero proof](p05_doublet_carrier_spin4_complement_graph_core_no-20261202.md) and [rank-one outer-core proof](p05_doublet_carrier_spin4_complement_outer_rankone_no-20261202.md) apply because they use only that visible block and the supported cross columns, not the invisible-invisible bottom. Thus a rank-one addition in the invisible bottom does not rescue visible rank two at total rank three.

Visible rank zero or one cannot lower the fixed rank-14 principal detector to rank nine with its three update channels. Visible rank three and total rank three have \(e=0\) and zero complementary remainder, so the complete augmented proof above applies.

At **total rank four**, the remaining visible-rank cases must not be conflated:

* Visible rank two requires exactly one escaping cross direction. Supported cross would already fail the rank-two obstruction. With one escape there is no remaining Schur rank.
* Visible rank three requires supported cross and a rank-one invisible Schur remainder. That remainder changes the six-probe bottom used in the rank-three proof, so this case is not excluded by it.
* Visible rank four requires supported cross and zero Schur remainder. Its four-dimensional visible factor is a new case.

No rank-four feasibility claim is made.
