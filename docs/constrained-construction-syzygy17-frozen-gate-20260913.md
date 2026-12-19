# Frozen constant vector-spinor syzygy gate

September 13, 2026. A bounded next-layer necessary coupling, not closure.

## Algebra forcing this test

Keep the explicit 1255 seed and copy/Z laws fixed. A new fermion Y1 of
engineering dimension 3/2 cannot enter the dimension-zero B0 row through
a local polynomial map: the required derivative degree would be negative.
It may enter the dimension-one X' and Z rows through constant maps c,d.
The old-to-new fermionic anticommutator blocks are therefore

```
F0 <- Y1: S(l,c),
Y0 <- Y1: S(l,c-d).
```

Both vanish exactly when S(l,c)=S(l,d)=0. Since these are constant in
momentum, an ordinary p-dependent vector-spinor gauge remainder cannot
hide a nonzero residual for every momentum. We impose strict zero on the
full 352-coordinate vector-spinor, not a timelike 320 quotient.

## Fixed finite span

Take Y1 to be an unconstrained full vector-spinor with 352 coordinates.
For each of the nine form copies in X', allow the invariant metric
adjoints of the L1 and L2 injections, with L2 absent at form degree zero.
The fixed output l injections are:

```
p0 L1; p1 L1,L2; p2 L1,L2; p3 L1,L2; p4 L2; p5 L2.
```

This gives 1+4+4+4+2+2=17 explicit coefficient channels. No completeness
outside their span is claimed. The full vector-spinor contains both its
spinor trace and gamma-traceless part; no gauge relation is imposed on Y1.

For a form basis mask I and vector-spinor index (a,t), the adjoint is

```
c_beta[I,(a,t)] = eta(I) eta(a)
                    sum_s L_beta[(a,s),I] C[s,t],
eta(I)=(-1)^(0 in I), eta(a)=(-1)^(a=0).
```

The physical metric is (-,+,...,+). L1 uses the lower free gamma Gamma_a
and upper form gamma Gamma^I. Thus the timelike free vector component of
L1 has an explicit minus sign absent from previous spatial quotient
screens. L2 is the signed contraction with the lower form index a.
The two invariant metric joins above are essential, not Euclidean
transposes. C is the pinned charge-conjugation pairing.

## Exact protocol and limits

Build all 17 ordered-charge matrix products on device, dimensions
11264 by 11264. Fit a homogeneous kernel over three primes using a fixed
32768-row sample. Rationally reconstruct every candidate, verify all
126877696 entries of each relation exactly, and verify nonzero coefficient
minors independently. The sample alone supplies no rank upper bound.
No zero-target particular vector is exported.

Use exact integer-valued tensor-core products with proven absolute bounds
below 2^24, independent int64 dot checks for every channel, at most two
int64 residual vectors together, and normal/memcheck/synccheck/replay.
Scientific arithmetic stays on device; host handles orchestration and IO.

Positive vectors give permissible constant couplings only. Degree-two
maps back into Y1, the remaining bosonic cancellation, all new diagonal
blocks, scalar-U embeddings and algebraic elimination are still missing.
The current 2685|640 presentation cannot be a full generic off-shell
32-supercharge module: the existing bound is at least 32768 per parity.
