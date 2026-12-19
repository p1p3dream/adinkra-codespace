# Strict fourform330: no theta12 first lift retains the lowest scalar head

## Theorem in the tested category

At fixed nonzero null momentum, a regular theta12-leading source in the strict four-form-330 parent satisfying the projected `P320 D A4=0` constraint through first momentum order has **zero `L330` theta10 scalar coordinate at radical grade `j=1`**. This statement covers every theta12-leading source in that category, not just the displayed 33-term zero-momentum witness. It does not address the other theta10 scalar grades, another parent, or a complete off-shell supergravity formulation.

## Finite support reduction

The `j=1` scalar row can receive theta12 source grades only `k=1,2,3`. The necessary ordinary-derivative symbol equations at theta11 target grades `j=0..3` involve source grades only `k=0..4`, giving **249** invariant source channels and **196** complex target coordinates. The necessary first momentum equations at theta13 target grades `j=1..3` involve source momentum defects only at `k=1..3` and theta14 correction grades only `k=1..4`, giving **208** invariant correction channels and **152** complex target coordinates. All other source and correction grades are structurally zero on these selected rows. Thus an identity on this finite block extends to the full theta12 source and theta14 correction families without assuming the omitted grades vanish.

## Exact certificate

The coupled real-form matrix has **249 source plus 208 correction columns**. Its 392 zero-momentum symbol rows and 304 first-lift rows have exact rational rank **332**. Appending the real `j=1` scalar row leaves rank **332**. Two independent modular reductions at 65,519 and 65,521 agree. More decisively, a **92-row rational identity** expresses the scalar row as a linear combination of the selected symbol and first-lift rows. The full identity has exact zero residual on all **457** columns. An independent sectorwise replay reconstructs its values from individual adjoint and momentum receipts, checks all 249 source columns against the scalar row, and checks zero on all 208 correction columns. It includes four original-forward correction controls and three original-forward momentum controls. The large `k=4/126` correction control checks 2,989,408 physical source records.

The exact scalar target is a one-dimensional Spin(9) singlet. Spin(9) averaging therefore promotes the invariant-channel obstruction to arbitrary regular sources and corrections at fixed null momentum: any nonzero scalar head could be averaged to a nonzero invariant one while preserving the linear covariant equations, contradicting the row identity.

## Interpretation and next step

The 33-term theta12 zero-momentum source remains a genuine scalar-positive symbol, but no first-order correction can make **that** scalar survive. The 92-row identity strengthens this to every theta12-leading source's `j=1` scalar. The remaining theta10 scalar grades are `j=2..9`, with multiplicities `(1,2,2,5,2,2,1,1)`. Their responses and coupled first-lift rowspaces remain separate calculations. The theorem does not imply irreducibility, indecomposability beyond the established category, intrinsic `Fhat` curvature closure, the physical quotient, or an off-shell extension of Einstein's equations.

Evidence: [exact row identity](../results/direct_splitting_fourform330_d1_20261031/theta12_whole_low_gate_exact_v1.json) SHA `b924f5cd2228c4f10488dc110e88bdb7fb816e4933ada210aa5c44c5d1fb0e95`; [independent all-column replay](../results/direct_splitting_fourform330_d1_20261031/theta12_whole_low_gate_independent_v1.json) SHA `478f7a60aa13fe13c3316e7c802cad35f7edbb21e20e4e4dc1f97dda38e1d609`; [two-prime triage](../results/direct_splitting_fourform330_d1_20261031/theta12_whole_low_gate_mod_v1.json) SHA `f51684e4927b575cc9a14534c5bf1a18ff8df96ec3200022e5dc484117666669`.
