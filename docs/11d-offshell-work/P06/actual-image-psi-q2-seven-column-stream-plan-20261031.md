# Finite q2 gravitino gauge-active stream

The q≤1 constrained-source family is one line of generic-nonnull rank 288 and misses the transverse trace 32. The q2 inventory adds seven maps, but only three act on pure gauge: one theta21 `00001` and two theta21 `30001`. The complete gauge-active source family through q2 therefore has seven columns: the three theta17 q0 maps, the theta19 symmetric q1 map, and those three theta21 q2 maps. All have combined source grade 17. Their field-to-D signs are respectively `+1`, `-1`, `+1`.

The immediate task is the **joint kernel**, not seven separate pass/fail tests. At `p=z`, assemble the same exact cell coordinates for each column in:

```
Fhat120(pure gauge), M_+(pure gauge), M_-(pure gauge), N_old(pure gauge).
```

Stream one source column and one operator response at a time under the shared GPU lock. Grade-specific PBW binaries avoid changing the shared header or allocating a seven-column dense ambient array. Maintain exact row-echelon bases for the accumulated residuals, preserving the entire candidate span. A nonzero 7-by-7 minor in the combined `Fhat/M_+/N` and `Fhat/M_-/N` systems would exclude every gauge-active correction for that branch. A surviving kernel must be checked against **all** filtered cells and the opposite Spin(10) gauge chirality before being called a Ward/source solution. A single favorable row or individual-column failure is not decisive.

The theta21 `00001` highest source and both theta21 `30001` highest seeds are exact. The missing artifact is the normalized `30001` Clebsch evaluation on the pure-gauge cubic. The monogenic projector in `actual-image-psi-q2-30001-monogenic-projector-20261031.md` fixes that abstract input; its `(8/13)(p²)^3` canary proves the channel is nonzero on gauge. The source export must include both chiral highest vectors, a checked coefficient bound, and mutation controls. The q2 `00001` standalone source failure and its nonspan with the q1 alternating spinor do not replace the seven-column solve.

If the gauge-active kernel is zero in both branches, the remaining gauge-inert q1/q2 spinor trace directions already have an exact nonzero two-column `M_sigma/N_old` minor. The gauge-inert q2 `01001` and `11001` targets cannot carry a transverse Spin(10) trace 16: the B5-to-D5 interlacing condition has λ₂=3/2 while a 16 has μ₁=1/2. The only gauge-inert q2 trace carrier is `00001`, whose source residual is already independent of the q1 alternating spinor residual. Therefore a zero seven-column gauge-active kernel would complete full-320 exclusion within q≤2. If a gauge-active kernel survives, its transverse source membership and `Fhat120` rank are the next tests. Neither outcome alone establishes physical-null 128 retention or full off-shell closure.
