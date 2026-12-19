# P03 generic feasibility and category audit

Date: 2026-10-28. Status: partial analytic gate, not accepted. P00 source normalization and P01 production interfaces remain incomplete.

## Completed within the original component presentation

- `generic-gauge-rank.json` reconstructs the internal formal `583 x 98` gauge matrix over `Q[p0,...,p10]`, with 968 nonzero coefficient triples. At `p=e0`, its entire nonzero evaluation is an 88-pivot diagonal submatrix with determinant 2.
- Ten explicitly generated polynomial `p wedge e_i` two-form columns have 1,650 zero three-form images. Their `Lambda_0i=p0` minor proves independence over the generic fraction field. This gives the matching upper bound and proves generic rank 88, with quotient `175|320`.
- A changed middle sign in the three-form gauge differential produces a nonzero mutation residual.
- `clifford-size-controls.json` checks exact Pauli-label anticommutation and full binary rank for 4, 16 and 32 generators, giving minimal graded blocks `2|2`, `128|128` and `32768|32768` over the complexified nondegenerate algebra.
- `category-audit.md` states the conditional strict full-32 obstruction and identifies the categories not covered by it or by earlier scalar/finite-resolution theorems.

## Not completed

No candidate auxiliary or constrained family has a certified generic rank here. Charge descent and full closure on any proposed quotient are not proved. This packet does not decide off-shell existence, scalar reduction or irreducibility. The historical paper-to-array normalization remains open in P00. No remote or GPU execution occurred for P03.

Recheck:

```sh
python3 scripts/offshell11/certify_generic_gauge_rank.py | cmp - docs/11d-offshell-work/P03/generic-gauge-rank.json
python3 scripts/offshell11/certify_clifford_size.py | cmp - docs/11d-offshell-work/P03/clifford-size-controls.json
```
