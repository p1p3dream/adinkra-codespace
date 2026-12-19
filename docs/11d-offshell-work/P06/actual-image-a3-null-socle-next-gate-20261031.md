# Next gate: physical-null three-form retention

The new polynomial three-form bridge is injective on the old 120-dimensional gauge quotient at generic nonnull momentum. It does **not** yet retain the physical 84 at generic null momentum. The null test must use the intrinsic image lattice, not just the pointwise image of `Fhat120 mod p²`.

Fix one split generic-null DVR with uniformizer `s=p²` and the already normalized physical Morita frame. The old on-shell three-form quotient is the Spin(9) `Lambda³(9)=84`. A nonzero equivariant map on one Spin(9) highest vector would be injective on that irreducible module, but only if the image is nonzero as a class in

```
I_sigma / s I_sigma,    I_sigma = Fhat120(C_sigma).
```

A zero pointwise `Fhat120(0)` value is inconclusive: image formation and specialization do not commute. Conversely, a nonzero ambient pointwise value is insufficient unless the source lies in `C_sigma` and the intrinsic image class is identified.

A bounded exact test should:

1. Transport the five already normalized `J1,J2,F1,F2,H` maps to a physical-null Spin(9) highest old three-form input. Use the same field-to-D reversal at theta18 and the same `S1=-5J1-20J2+14F1` coefficients. Independently reconstruct at least one source coordinate from the abstract Lorentz map, not only from transported payload bytes.
2. Verify `M_sigma S1=N_old S1=0` as a polynomial identity or by the existing global proof, then retain the **un-divided** `Fhat120 S1` in the image lattice. No division by `s` is permitted.
3. Expand the exact image through `s^8`, the bound supplied by `Fhat120²=c s^8 Fhat120`. Compute its class modulo `sI_sigma`, rather than merely its ambient coefficients modulo `s`.
4. Compare its radical parity, N-degree support, and Spin(9) type with the known physical `84` socle. The scalar physical socle has odd radical parity. A parity mismatch would exclude this unchanged bridge from the physical socle; a matching nonzero class would be a genuine retention witness.
5. Repeat any positive result in both sign branches and test an independent null-chart or exact Lorentz transport. Mutation controls should alter the theta18 reversal sign and one Clebsch coefficient.

The expected deliverable is either one explicit nonzero 84-class image and its lattice witness, or an exact obstruction for this particular `S1` bridge. Neither result alone supplies gravitino compatibility or off-shell closure.
