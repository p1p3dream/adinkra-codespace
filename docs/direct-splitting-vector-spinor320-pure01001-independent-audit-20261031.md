# Independent audit of the pure cubic 320 scalar anchor

The tested operator is the nonfactorizing `p D^3` channel on the strict
gamma-traceless vector-spinor parent `P_320 tensor C_sigma`. This is a
fixed generic-null source and scalar-image test, not a physical-quotient
or off-shell theorem.

The invariant charge two-form is `C`, with `C^-1=-C`. Directly forming
`C wedge e_i` and applying the saved three-form contraction gives
`Lambda_C(C wedge e_i)=-15 e_i` for **all 32** basis spinors. Hence

```
T_pure = 15 T + C wedge Lambda_C(T)
```

has zero charge contraction. The unprojected tensor has 16 nonzero
contraction components, so this is a material subtraction rather than
an identity. It is Spin(11)-equivariant because `C` is invariant. The
complete `p D^3` Hom inventory has only the `00001` and `01001`
channels. The `00001` component is the factorizing `C wedge S` term;
therefore the nonzero primitive remainder is the unique `01001`
channel. This conclusion uses the Hom inventory, not the false assertion
that the full primitive exterior-three space equals `01001`.

The archived exact `dual_longitudinal` source uses the Spin(9)-invariant
pairing `H=C Gamma(w1)` and is gamma-traceless for all 16 external
spinor columns. Every scalar coefficient is in the complete source
`K_16` type, which is contained componentwise in both `C_sigma`
branches over the split DVR. This is strict source membership, not a
post-contraction type argument. The full Lie covariance of the cubic
tensor and the invariant pairing are separately certified inputs.

I decoded the original and projected exterior payloads. Applying the
displayed projector to every original record reproduced **all 592**
projected records and the payload hash
`7031f1053812537190bc6fab759df87937bcc0f3b344e1c17fe6e9f26c16aeb1`.
Weyl reduction of those records reproduced all **608** PBW records and
hash `fbf30ce72f424b96a66d0ddd668c21ecba6bcdc9c5016c80cf23ee27997b2546`.
Their momentum orders are `(608,0,0)` for `s^0,s^1,s^2`, so this
particular source has no hidden positive-order leading correction.

Rebuilding the scalar `K_16,N=2` source contraction gives 200 supported
terms per external spinor. The pure operator's leading `N=3` output has
704 terms. Its four independent physical evaluation coordinates are

```
(-15969639628800, +15969639628800,
 +15969639628800, -15969639628800),
```

while the primitive scalar reference has `(48,-48,-48,48)`. All four
ratios are exactly `-332700825600`. Dividing by the **same**
`130*192^2` operator/Fock normalization used for the reference gives
`-277695/4`, a nonzero unit in the old intrinsic scalar image lattice.
The Spin(9)-invariant `N=3` scalar is one-dimensional, so the complete
covariance and N-eigenspace checks, not four arbitrary sampled cells
alone, justify proportionality to the scalar generator.

The bound direct receipt is
`results/direct_splitting_vector_spinor320_cubic_null_20261031/pure01001/dual_longitudinal/receipt.json`,
SHA-256 `3db72623a644952cacb585d791cf6bd268515dad44b49c438e4f8a21b837e40c`.
This audit does not determine the full odd-16 image lattice, its incoming
radical map, gauge laws, a physical quotient, or a global action.
