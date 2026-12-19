# A one-cell non-gauge closure witness for the frozen component laws

Date: 2026-10-28. Scope: the existing 231-boson, 352-fermion component transformations with their fixed internal formal gauge map. This is not a no-go theorem for enlarged or modified formulations.

`P00/minimal-closure-witnesses-v1.json` rehashes the historical `QGAUGEP1`, `EQSUSYP1`, `BOSGAUH1` and `FERMEUH1` payloads and recomputes one fermion closure coefficient. For charge pair `(0,0)`, input `psi_(1,1)`, output `psi_(1,1)`, and the coefficient of `p0`, the BF source column is identically zero across all 231 bosons, so both field-transformation products vanish without cancellation. The translation term is `12`, making the closure residual `-12`. The historical scaled identity reads `9*(-12)=-108=J9 KF`; its gauge-image term is zero at that row and momentum. The raw `H9` lift coefficient is `-108`, but multiplication by the gauge map kills it because `K_psi(epsilon)_(a,s)=p_a epsilon_s` and the output vector index is `a=1` at `p=e0`.

This also gives a direct **non-gauge** witness, not just an omitted-term mutation. Let `R_a(p)` be this fixed charge-pair and input-column closure residual at one chosen output spinor index. Any gauge factorization over `Q(p0,...,p10)` would require `R_a(p)=p_a T(p)`, hence the polynomial wedge identity

```text
p0 R_1(p) - p1 R_0(p) = 0.
```

At `p=e0`, the left side is `-12`, so this polynomial is not zero. Therefore the frozen closure residual does not lie in the field-level gauge image even over the momentum fraction field. In particular, no local polynomial gauge lift can remove this Euler defect while keeping the old transformation laws and gauge map fixed. This is consistent with the historical Euler-dependent closure identity, not a new full replay of that identity.

The witness does **not** exclude added auxiliary fields, changed old-old transformations, enlarged gauge maps, constraints, derived presentations, or on-shell quotienting by the Euler operator. It does not by itself prove that the supercharges descend to the old gauge quotient; the full `QK=KQ_param` certificate remains a separate gate.
