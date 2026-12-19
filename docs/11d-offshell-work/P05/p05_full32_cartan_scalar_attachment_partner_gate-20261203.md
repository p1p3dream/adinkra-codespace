# A scalar attachment hits the old equation surplus and forces a distinct spinor

The [scalar order-two calculation](p05_full32_cartan_lorentz_scalar_parameter_order_two-20261203.md) binds the actual Lorentz descendant σ. The first-order correction u_s exists; the second-order residual ω_s=Du_s is a nonzero multiple, modulo boundaries, of the **already known** extra count-five scalar Cartan H³ class. It is not a new equation obstruction in addition to that class. The independent 16-by-16 minor has determinant 1281248722130463564814992015360. H² in the first-correction sector is zero, so no other first primitive removes this residual.

## What the corresponding cell pair would do

On the pinned trait dt_s=δ²ω_s for t_s=σ+δu_s, and [ω_s] has exact length two. Apply the earlier [two-term attachment construction](p05_full32_cartan_order_two_repair-20261203.md) with this input: if T_s,W_s lift t_s,ω_s, put h_s=δ²W_s−dT_s and g_s=dW_s. At the null fibre, adjoining dS_s=−h_s and dE_s=g_s would remove the missing scalar descendant and the unwanted equation line, not the ordinary first-normal response. Indeed [g_s(0)] maps to zero in ordinary H⁴, while the physical response maps to a nonzero ordinary equation. The prior vector and trace-spinor pairs cannot kill this scalar by a constant compact-equivariant linear map at k. This is an algebraic consequence of those connecting maps, not an audited extended supersymmetry action.

## A distinct partner is compulsory on the trait

Let R_i(δ) be a radical charge on the regular Cartan complex. On the central fibre all radicals kill [σ], by the [commuting-rotation orbit argument](p05_full32_cartan_nilpotent_wave_orbit-20261203.md). Choose a null cochain a_i with d₀a_i=R_i(0)σ. Then R_i(δ)t_s−d(δ)a_i is divisible by δ. Its differential is −δ²R_i(δ)ω_s, so δ[R_i(δ)ω_s]=0. This argument is at the level of cohomology and does not require solving for a_i to predict the annihilator.

The family cannot be zero: for a nonisotropic charge direction i one has R_i(δ)²[ω_s]=δh_ii[ω_s]≠0 because [ω_s] has length two. The compact equivariant map from the irreducible 16-spinor into trait cohomology is therefore injective over the constants on this family, and its image has exact length one. Moreover this is **not the same 16** as the [vector attachment's partner](p05_full32_cartan_omega_trace_length_one-20261203.md). The trait differential preserves radical count modulo two. The charge applied to ω_s has counts four and six (even); the charge applied to the vector ω has counts five and seven (odd). Their nonzero classes lie in disjoint summands. This conclusion is for preserving the old action and following both bound torsion generators, not a minimal roster theorem for every construction.

The [literal null-fibre certificate](p05_full32_cartan_scalar_attachment_partner-20261203.md) resolves the reduction question: the actual count-four spinor raises the genuine incoming rank from 55 to 56. The certificate does not itself test the full trait. To verify the separate length-one argument coefficientwise, use the regular primitive (d(δ)a_i−R_i(δ)t_s)/δ.

## Second charge: null result and full-trait test

The [second radical receipt](p05_full32_cartan_scalar_partner_second_radical-20261203.md) verifies the new spinor's length-one primitive coefficientwise. Both antisymmetric second field images at null are boundaries. The 36 and 84 have the predicted ghost-two source multiplicities (24,25,5) and (34,35,7), and the actual primitives have 7,800 and 16,790 evaluated entries. Neither channel requires a new field class on this null test.

For a stronger test, write p_j for the regular primitive with d p_j=δR_jω_s. Project with the same antisymmetrization in both definitions: Z=P R_[i p_j] and Y=P R_[i R_j]ω_s. Then dZ=−δY. Test whether Z(0) is a boundary, not whether Y(0) is a boundary again. The compact character calculation for count one predicts ghost-one source multiplicities (4,1) in the 36 and (5,1) in the 84. A genuine b satisfying d₀b=Z(0) gives the regular q=(d b−Z)/δ, hence both d q=Y and d b−δ q=Z. This would verify the antisymmetric parameter and field equations on the pinned trait only. If no b exists for the saved p, classify admissible changes of p before claiming an obstruction to the attachment. The symmetric scalar return and Lorentz descent are separate tests.

## What passed on the trait; what the next bracket must reproduce

The [regular 36/84 receipt](p05_full32_cartan_scalar_second_radical_trait-20261203.md) verifies both field and parameter identities coefficientwise with p fixed. There is no need to rerun either antisymmetric projection.

For the symmetric return (symmetrization with weight 1/2), the field residual is identically zero by the Clifford bracket. From δp_j=d a_j−R_j t_s one obtains δ(R_(i p_j)+h_ij t_s)=−d R_(i a_j). Thus it suffices to check that the constant coefficient of R_(i a_j) vanishes. The resulting regular parameter primitive is −R_(i a_j)/δ. This checks all symmetric components, not only the scalar trace.

There is an independent normalization check for the following pair test. On the relative presentation write e,s for the scalar field and parameter and e_k,s_k for the spinor slots. Use d s=δ²e, d s_k=δe_k, and q_i acting on (e,e_k,s,s_k) as (e_i,δh_ik e,−δs_i,−h_ik s). Direct substitution gives {q_i,q_j}−2δh_ij=dK_ij+K_ij d, with K zero except
[
 K_{ij}e_k=h_{jk}s_i+h_{ik}s_j-2h_{ij}s_k.
]
The ordered contraction with h inverse is **−30** on the spinor field-to-parameter slot: the first two terms contribute one each, the third contributes −32. It is not the vector attachment's −14. This only fixes the presentation-side defect. The corresponding bracket of the lifted charges must still be tested against the actual Cartan readout and, ultimately, the genuine pullback gauge image.

## Remaining spinor-input pair test

The [single-charge receipt](p05_full32_cartan_scalar_spinor_charge_gate-20261203.md) binds all four slot homotopies on the trait and proves the pair defect is identically zero on both scalar inputs. This leaves only the spinor field and spinor parameter. For each symmetric pair type T, the null parameter defect has ghost one and count zero (R₀ acting on a count-one parameter primitive, plus count-zero cleanup terms). Thus a compact-equivariant ghost-zero primitive is in the invariant part of S* ⊗ U ⊗ T. Using the compact weight panel, the source multiplicities for T=1,9,126 are **0,1,1**, respectively; the corresponding ghost-one target multiplicities are **1,3,5**. In particular the scalar contraction of the saved parameter defect must literally vanish at null to pass. Neither the target dimensions nor the presence of a primitive candidate prove the equations. After a genuine primitive passes, use dsχ=δeχ for regular division and test the actual field defect before combining the two spinor slots with the scalar slots.
