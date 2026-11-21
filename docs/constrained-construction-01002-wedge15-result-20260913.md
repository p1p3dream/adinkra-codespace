# Exact repeated-block wedge arrow and its commutant restriction

The GPU certificate is sealed at
`results/constrained_construction_01002_wedge15_v1/sealed_report.json`, SHA256
`ae97d54a1241a7a362fdd5c1e149e767a8246339db7707d05b3caed3caee55ec`.
All41 direct bindings were independently checked after sync.
Normal/memcheck/synccheck/replay took1.030/7.602/2.806/0.944 seconds.

With source copies in original fixture order and the normalized two-copy
basis sealed by the target15 gate, the exact matrix is

```
W = [      0         0  -1008  0   21600 ]
    [ 140400 -26460000   4032  0  -86400 ].
```

There is no denominator. Its rank is exactly2, with columns1 and3 having minor
141523200. All1,260,810 ambient coefficient identities and3,776,645 raising
coordinates pass; the literal changed-coefficient control is detected.
All661 prefix states were evaluated. Maximum intermediate coefficient864000,
absolute accumulation bound266896708096, and maximum output213840000 all
satisfy the producer's pre-product signed64 guards.

## Precise commutant consequence

Let X be a5 by5 endomorphism on this01002 multiplicity space and Y a2 by2
endomorphism on the adjacent01001 space. The exact necessary equation is

```
Y W = W X.
```

Because W is surjective, Y exists uniquely for a given X exactly when X
preserves ker(W). An explicit integer kernel basis, checked directly against
the displayed matrix, is

```
k1=(2450,13,0,0,0)
k2=(0,0,0,1,0)
k3=(0,0,150,0,7).
```

These are independent and rank-nullity makes them complete. Therefore this
channel gives the six independent linear restrictions W X k_j=0. In a basis
adapted to the3-dimensional kernel and2-dimensional quotient, X has arbitrary
3 by3 and2 by2 diagonal blocks, arbitrary3 by2 upper block, and zero2 by3
lower block. The allowed X space has dimension19.

This is NOT a splitting certificate: the one-arrow commutant still contains
many idempotents, and no full supercharge-invariant carrier has been closed.
It is not an irreducibility or indecomposability conclusion. It is an exact
coupling constraint on mixing the five repeated copies, stronger than their
representation count alone.

## Next independent arrow

The invariant contraction S tensor Lambda14 S -> Lambda13 S uses the same
427-term coupled input, so no new Clebsch solve is needed. The two degree13
01001 fixtures already exist and were checked in
`results/adynkra_11d_level15_bridge_validation.json`. Their weight space has
161432 coordinates. A second exact2 by5 matrix can impose preservation of
another kernel; it must not be assumed independent before calculation.
