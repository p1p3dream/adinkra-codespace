# Theta-22 one-derivative Weyl comparison

September 12, 2026.

## Status and scope

The full determining sector passes 4,244,160 stored-support coefficients
on all 1,544,400 radical-degree-two source states, with zero residuals.
An independent 1,024-source frozen check passes. Full memcheck,
synccheck, and two byte-identical ordinary replays pass. The ordinary
pair took 1.501 seconds including file IO. Receipts are in
`results/scalar_theta22_weyl_v1/report.json`; retrieval integrity is
recorded separately by the session auditor.

This constructs a one-derivative Weyl comparison. Multiplication by one
more momentum gives the Weyl part of the common two-derivative problem.
It does not settle later theta levels or full off-shell irreducibility.

## Exact operators

Let A0,...,A6 be the seven primitive theta-23 fermionic operators.
Define Wi=P540 Alt10(Q_R Ai)/d_i, with

```
d = (3240,3240,5400,5400,3240,3240,3240).
```

These are fixed rational Lorentz-covariant degree-five operators.
The constants normalize the determining-coordinate tables; no claim
that they are primitive divisors of every ambient tensor component
is needed or made. The TH22TOP1 export checks exact division on the
stored coordinates and the independent physical target projection.

Let E_e=D(Gamma_lower_e) D(slash p) on Lambda^10 S. Set

```
R_e = p_e (-4020678 W0 + 29304585 W1 + 20503125 W2)
      + 131594 W0 E_e - 1596380 W1 E_e.

R_e | C = 10388250 p_e T,
T = 3 F_C,W,
F1 = R / (3 * 10388250).
```

The target normalization follows from eight active omissions of the
previous physical target (3/8) F_C. It is independent of the fitted
ambient combination. All denominators in F1 are constant integers.

## Completeness of the finite check

At k=10, an r-radical source has boost weight r-5. A degree-six map
into V tensor Weyl has output weight r+1, while the target maximum is
three. Thus it vanishes on r>=3. At r=2 it has the form p tensor the
44-dimensional top Weyl space. The forty-four determining Cartesian
coordinates are those specified in the null-boost support lemma.

The generic verifier tests p_f R_e at f=e=0. Since p0=1 at the pinned
null momentum, this tests R0 itself. The one-derivative boost argument
therefore proves the stronger identity directly. Covariance extends
it to the punctured null cone; no unsaturated origin claim is added.

The compact catalog contains all 1,735,448 r<=2 sources. Source IDs,
inverse maps, key buckets, constrained membership, and bitmask ranks
are checked. Structural gamma masks identify coefficients that are
identically zero, not merely numerically small.

## Controls and arithmetic

The target mutation detects 2,956,032 residuals. Independent source
controls check 38,300 E entries and 383 direct L sums, with 326 nonzero
one-body mutations. L is checked even though its final coefficient is
zero in this Weyl formula. The final precombination maxima need only
37 and 34 bits; the generic verifier nevertheless uses signed 128-bit
precombinations and final sums.

The input coefficient gate is below 2^70. Together with signed-32-bit
seed entries, seven channels, at most 100 E terms of size two, and
730 L terms of size 220, this bounds every final absolute sum below
2^124. All mathematical arithmetic is on the GPU. Host IO, compilation,
process control, and provenance hashing remain CPU work.
