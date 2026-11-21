# Undressed gravitino source has no nonzero ambient rank-120 gauge descent

## Exact result

The ordinary scalar source at theta17 contains two `00001` spinor copies and one `10001` gamma-traceless vector-spinor copy. For the complete **constant, undressed** Lorentz-equivariant family from the old field `V tensor S32`, no map with **nonzero image** descends through the old gauge transformation `delta psi = p tensor epsilon` into the ambient image `Fhat120(U)`. One nonzero source combination descends only as the zero image map. This is an exclusion of this three-coefficient family only. It does not exclude derivative-dressed maps, another parent, or a map into a different constrained construction.

The `10001` source highest seed is the archived exact theta17 kernel, SHA-256 `1fb0a6d1169313ec5c0f5644a75a445b5cb61cbea2e58380fd98231f6879735a`. Its five exact PBW descendants give the Spin(10)-highest vector `G` in the gamma-traceless field component. In the fixed vector/spinor weight basis,

```
G = 5(z,e0) + (v5,e1) - (v4,e2) + (v3,e4) - (v2,e8) + (v1,e16).
```

The complementary `00001` field highest vector `T` has coefficients `(1,-2,2,-2,2,-2)` in the corresponding six coordinates. Direct raising equations give the exact old gauge-vector decomposition

```
z tensor e0 = (2/11) G + (1/11) T.
```

The source image of `G` has 373,686 nonzero theta17 masks. The two independent `00001` source seeds are `Omega16 wedge e0` and `(L^8/8!) wedge e0`, with 373,686 and 6,435 nonzero masks. `Omega16` is the archived primitive Lorentz scalar and `L` the exact invariant bivector. Both seed maps are Lorentz-equivariant by exterior multiplication with an invariant scalar, and their highest seeds pass all simple raising checks. Their independence has an exact source-mask witness. The three-source payload is `actual-image-psi-three-copy-gauge-highest.bin`, SHA-256 `3f1659a26e19e819c0519c342fa3dd4e43f99dcfac6c3bb2016906dd181ab53c`.

At the unit nonnull momentum `p=z`, the exact `Fhat120` numerator is the bound `(A+660 I)` charge-`|q|=6` filter. The GPU assembled each theta17 source PBW matrix by two independent exact methods and compared all 2,400,846 rectangular cells per source before applying the filter. On the first Spin(10) spinor chirality, the filtered three-column matrix has **rank 2**, with first two pivot rows

```
(446054400, -55756800,  283140)
(390297600,  27878400, -141570).
```

An exact scan of all 2,400,846 cells annihilates their cross-product row. The unique kernel is proportional to `(0,13,2560)` in the ordered source basis `(10001, Omega16 wedge S, (L^8/8!) wedge S)`. In particular, the gamma-traceless coefficient must be zero for any gauge descent. This is a necessary conclusion from one chirality, not yet a full Ward identity.

Apply the fifth B5 lowering root to the two spinor seeds to obtain the highest vector of the opposite Spin(10) chirality. The candidate `13 Omega16 wedge e1 + 2560 (L^8/8!) wedge e1` passes its five exact highest checks and has 374,406 nonzero masks. Its filtered image is **exactly zero** in all 2,400,846 cells, despite 768,710 nonzero raw PBW cells. Thus the same trace combination kills both irreducible Spin(10) chiral halves of the old gauge parameter at `p=z`. Spin(10) equivariance extends each highest-vector zero over its 16-dimensional half, Lorentz covariance extends it to the nonnull orbit, and polynomial density gives the strict global gauge Ward identity without division by `p^2`.

That surviving Ward combination is nevertheless an **ambient zero identity**, not gravitino retention. It factors through the field gamma trace `Gamma^a psi_a`. On pure gauge inputs, the trace is `Gamma(p) epsilon`; for nonnull `p`, `Gamma(p)` is invertible because `Gamma(p)^2=p^2 I`. The pure-gauge traces therefore span the entire spinor target. Since the filtered trace combination vanishes on all pure gauges, it vanishes on **every** old gravitino input at nonnull momentum, then globally by polynomial density. The only Ward-compatible vector in this undressed three-dimensional family has zero image. No nonzero map from this family can retain the generic-nonnull 320-dimensional old gravitino quotient in `Fhat120(U)`, hence none can do so in the smaller constrained image `Fhat120(C_sigma)`.

## Validation and boundary

The one-copy `10001`, complete three-copy first-chirality, and opposite-chirality probes each passed normal, replay, memcheck and synccheck with byte-identical reports and zero sanitizer errors. A single input-coefficient mutation changes the one-copy image amplitude, raises the three-copy Ward matrix rank from 2 to 3 with exact nonzero minor `45140077235404800000`, and changes the opposite-chirality image from zero to 360 nonzero cells. Exact input, code, report and mutation hashes are in these seals:

- `rank120-psi10001-gauge-v1/seal.json`, SHA-256 `b488c4a5cefb245a600a0b2a64783f5ac16fad108bc92bf76a150ab338f69a78`;
- `rank120-psi-three-copy-gauge-v1/seal.json`, SHA-256 `6d6b9cc6fc25abc47029b060d874bc1ad5175ca4d73f3b6525e10d4c39fc33f7`;
- `rank120-psi-trace-opposite-v1/seal.json`, SHA-256 `95f782f91d68ce195cee23faf235f905c04acea5bff69daa51dc68804df97a14`.

The next family needs an explicit momentum-degree bound and a complete Clebsch/source basis before another Ward screen. This result does not settle the null physical `128` gravitino class, full auxiliary construction, off-shell closure, or irreducibility.
