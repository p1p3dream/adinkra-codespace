# The compact scalar charge-pair defect has a second homotopy

**Result.** The compact scalar contraction of the actual pairwise charge defect is null-homotopic on all four slots of the vector-plus-trace presentation over the pinned trait. This checks both \(e_V,e_\chi\) fields and both \(s_V,s_\chi\) parameters. It does not decide the non-scalar contractions or establish off-shell closure modulo genuine gauge.

## Contract the actual defect

Use the [two-pair presentation](p05_full32_cartan_two_pair_chain_gate-20261203.md) with \(d_Ls_V=\delta^2e_V\), \(d_Ls_\chi=\delta e_\chi\), and the literal Cartan map \(f\). Keep the vector homotopies from the [full-trait traceless test](p05_full32_cartan_omega_traceless_full_trait-20261203.md) and [trace length-one test](p05_full32_cartan_omega_trace_length_one-20261203.md), and the actual [spinor homotopies](p05_full32_cartan_spinor_input_homotopies-20261203.md). The replay reconstructs their cochains from the sealed coefficients and matches the relevant evaluation digests. It does not re-solve these individual homotopies.

The relative charge has a bracket defect \(d_LK_{ij}+K_{ij}d_L\), with
\[
 K_{ij}e_\chi=(A_iB_j+A_jB_i-2h_{ij})s_\chi
\]
and zero on the other generators. For the convention \(R_if-fq_i=dH_i-H_id_L\), form
\[
 F_{ij}=fK_{ij}-R_iH_j-R_jH_i+H_iq_j+H_jq_i.
\]
This is closed in the homotopy complex: \(dF_{ij}+F_{ij}d_L=0\). Contract ordered charge pairs against \(h^{ij}\), without averaging. In the actual trace basis the contracted \(\sum h^{ij}A_iB_j\) is \(9\,1_U\), so the contracted \(K\) sends \(e_\chi\) to \(-14s_\chi\). The checker verifies these normalizations and evaluates every coefficient of the contracted \(F\), using the same signed wedge/contraction and active parity as the individual-charge checks.

## A regular second homotopy on fields and parameters

For a torsion pair with \(d_Ls=\delta^k e\), choose \(G_s\) such that \(dG_s-F_s\) is divisible by \(\delta^k\), and set \(G_e=(dG_s-F_s)/\delta^k\). Closure of \(F\) then gives \(dG_e=F_e\). This choice checks the two slots together, rather than killing the field defect independently and assuming parameter compatibility.

- **Vector pair, \(k=2\):** \(F_{s_V,0}=0\) exactly. The order-one coefficient \(F_{s_V,1}\) is \(d_0g\) for an explicit \(g\) in the one-dimensional count-two, ghost-zero vector cochain space. The receipt gives its rational coefficient in the exact compact basis. Choose \(G_{s_V}=\delta g\), \(G_{e_V}=Dg-F_{s_V,2}\).
- **Spinor pair, \(k=1\):** \(F_{s_\chi,0}=0\) exactly. Choose \(G_{s_\chi}=0\), \(G_{e_\chi}=-F_{s_\chi,1}\).

All four polynomial identities \(dG-Gd_L=F\) are verified on the dense Cartan orbit. No change of the saved \(H_i\) is necessary for this scalar component. The result does not assert a strict action or a solution to the higher compatibility conditions.

[Replay checker](../../../scripts/offshell11/p05_full32_cartan_scalar_pair_coherence.py) and [exact receipt](p05_full32_cartan_scalar_pair_coherence-20261203.json).
