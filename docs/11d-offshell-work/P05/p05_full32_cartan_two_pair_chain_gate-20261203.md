# From a trait cohomology module to an action on its presentation

**Result on the chosen line.** The [traceless 128](p05_full32_cartan_omega_traceless_full_trait-20261203.md) is an actual boundary under the full charge, with a constant primitive q, and the [trace 16](p05_full32_cartan_omega_trace_length_one-20261203.md) has annihilator exactly (δ). For the selected generator this realizes the [two-type model on generated cohomology](p05_full32_cartan_trace_partner_trait_gate-20261203.md): the first charge factors through gamma multiplication, and the anticommutator uniquely fixes its return there. This is not a chain-level supersymmetry action.

## Present the two torsion summands

Use a free presentation L with field slots eV, eχ of ghost three, parameter slots sV, sχ of ghost two, d sV=δ²eV, d sχ=δeχ. Each slot carries the indicated full compact type. Define f:L→B by eV↦ω, sV↦t, eχ↦χ, sχ↦p, using the explicit primitives dt=δ²ω and dp=δχ. Absorb the chosen normalization of the trace projector into χ and p together: write A_i χ and A_i p for their evaluation on γ(v)i. Fix B_i by the pinned charge anticommutator, not by a separate normalization fit. On fields the candidate relative charge is eV↦A_i eχ, eχ↦δB_i eV; on parameters it is sV↦−δA_i sχ, sχ↦−B_i sV. The minus signs ensure it anticommutes with the differential on L. These maps need not satisfy the charge brackets strictly on the free slots.

## The vector-input compatibility follows from the two receipts

Abbreviate R=R_i(δ), d=d(δ), and let P be the traceless projection on the packaged charge-vector tensor. The traceless receipt gives PRω=dq and PRt=d(c₀+δc₁)−δ²q. The trace-length receipt gives (1−P)Rω=A_iχ and (1−P)Rt=da−δA_i p. Adding, the two vector-input equations for the discrepancy F=Rf−fQ are
* F(eV)=dq;
* F(sV)=d(a+c₀+δc₁)−δ²q.

Thus F=dH−Hd on both vector slots, with actual cochains as witnesses, not just a vanishing obstruction on cohomology. This addresses the source of a potential secondary obstruction at parameter degree.

## The spinor-input test

For a spinor input seek h, l with
* dh=Rχ−δ B_i ω;
* dl=Rp+B_i t+δh.

The second right-hand side is closed by the first equation and anticommutation. An h can change by a closed cochain, so for fixed f the secondary class must be tested modulo δ times degree-two cohomology. Vanishing of the field-level class alone does not decide it. Use the already bound coefficients, retain freedom in h, and distinguish a failure for fixed p from a failure for all presentations. Even complete success for individual charges would leave simultaneous bracket compatibility, higher homotopies as needed, the physical pairing, and covariance away from this line to check.
