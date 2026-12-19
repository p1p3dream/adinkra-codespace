# All three length-one inputs pass the ambient mixed gate

The vector-family spinor, scalar-family spinor and 36 all pass for both mixed pair types, 16 and 128, with the saved individual homotopies. Together with the [scalar](p05_full32_cartan_ambient_mixed_scalar_input-20261203.md) and [vector](p05_full32_cartan_ambient_mixed_vector_input-20261203.md) blocks this completes all five relative input families.

Use the fixed graded defect \(O=fK+N'H+RG+Gq-H\ell\). The literal calculation reconstructs the individual parameter homotopies from the stored coefficients and includes all intermediate terms. In particular the vector-spinor uses the existing vector and scalar-spinor intermediate maps, and the 36 uses the scalar-spinor and vector terms with their sealed coefficients. The Cartesian coefficient transport uses the Lie action on each spectator tensor factor.

| Input | Actual \(O_s\) coefficient supports | Ghost-zero \(J_s\) support | Regular \(J_e\) support |
|---|---:|---:|---:|
| Vector-family spinor | 24,696; 960,200 | 43,904 | 964,224 |
| Scalar-family spinor | 1,984; 185,044 | 3,968 | 186,688 |
| 36 | 88,128; 3,701,744 | 156,672 | 3,713,600 |

The opposite active Clifford pair determines the unique ghost-zero candidate for each linear-lambda defect. For every input the checker verifies **all 32 active and radical lambda coefficients**, covering both compact pair types with the same fixed first homotopies. It verifies the compact generators on each candidate and uses exact regular division \(J_e=(O_s-dJ_s)/\delta\) for the parameter identity. The companion field identity follows exactly from \(dO=Od\) by torsion-free cancellation. The actual arbitrary-field gauge condition is checked in the separate [mixed pullback audit](p05_full32_cartan_ambient_mixed_pullback_audit-20261203.md).

[Exact receipt](p05_full32_cartan_ambient_mixed_length_one-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_ambient_mixed_length_one.py).
