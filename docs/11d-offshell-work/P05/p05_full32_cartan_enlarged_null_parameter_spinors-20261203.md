# Both enlarged spinor parameter readouts pass at null

The literal null rotation of the vector-family spinor parameter has a count-two spinor component equal, modulo genuine boundaries, to **\(1/9\)** of the new scalar-family spinor parameter in the stated normalization. Its traceless 128 component is exact. Both count-one components of the scalar-family spinor parameter are exact. This is a necessary null-fibre parameter condition, not a descent result on the full momentum family.

## Literal input and compact projections

Reconstruct \(p_v(0)\) and \(p_s(0)\) from the cached coefficients of the two length-one certificates, checking their actual evaluation hashes. Identify the vector family's gamma trace basis with the standard spinor by matching the highest-weight vector at scale one and transporting it by the compact simple roots. Every simple-root matrix agrees in this identification. The rotation uses both the coefficient-space tangent and the retained right-Clifford term, including the spectator term in the tangent action. As a convention and sign control, applying the same rotation with the vector spectator to the archived \(z\) and tracing gives the literal \(\sigma\) exactly.

The two spinor inputs produce vector times spinor, with trace 16 and traceless 128. The boundary panels come from genuine degree-one Cartan cochains, using the compact character and exact stabilizer equations on the dense evaluation orbit. The trace 16 at count two may also use the actual \(p_s(0)\), with one equivariant coefficient. No additional parameter is available in the other three rows.

| Input | Count | Channel | Boundary / allowed / appended rank | Result |
|---|---:|---:|---|---|
| \(p_v(0)\) | 2 | 16 | 11 / 12 / 12 | \(d_0b+p_s(0)/9\) |
| \(p_v(0)\) | 2 | 128 | 21 / 21 / 21 | Exact |
| \(p_s(0)\) | 1 | 16 | 4 / 4 / 4 | Exact |
| \(p_s(0)\) | 1 | 128 | 8 / 8 / 8 | Exact |

The four rational primitives have respectively 2,716, 16,496, 432 and 2,480 evaluated entries. The checker verifies their differential equalities on every evaluated coordinate.

## Restoring the active term

The removed term of the physical rotation is \(+\tfrac12 T_{\mu i}h^{ik}S_kR_\mu\). At the null fibre the relative parameter differential vanishes. The verified parameter charge maps therefore give \(R_\mu f(s)=f(Q_\mu s)+d_0H_\mu(s)\). Acting with \(S_k\) takes the difference to another boundary. The remaining term is not set to zero: it is exactly the active descendant of the vector parameter from the vector-family spinor input, or of the scalar parameter from the scalar-family spinor input. The two contracted coefficient arrays have 400 and 80 nonzero entries, respectively, in the allowed readout.

[Exact receipt](p05_full32_cartan_enlarged_null_parameter_spinors-20261203.json) and [checker](../../../scripts/offshell11/p05_full32_cartan_enlarged_null_parameter_spinors.py).
