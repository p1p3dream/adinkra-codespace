# Independent normalization contract for the 935 quartic join

This gate fixes the scalar and sign of the unique `(40000)` intertwiner without
reading the ID-5 highest-weight coefficients in its construction route. It does
not yet assert the `935 by 935` join.

## Bound inputs

The source is the sealed GPU `Sym^4(V)` Chevalley and trace payload. The target
uses the canonical degree-8 exterior weight-basis routines. The published target
inventory is bound only for the separate multiplicity-one statement. The direct
kernel constructor does not ingest its ID-5 coefficient payload.

The historical `SCALP4S1` scalar payload is read only after the independent
construction has finished. It is an end-point comparison, not a construction
input.

## Source pin

Let `z=x_10` and use the cleared inverse-metric quadratic

```
q = 4 x0 x1 - 4 x2 x3 + 4 x4 x5 - 4 x6 x7 + 4 x8 x9 - z^2.
```

The pinned primitive source vector is

```
STF(z^4) = primitive(q^2 + 26 q z^2 + 65 z^4).
```

The GPU constructs it in the canonical 1,001-column symmetric quartic basis and
applies every row of the sealed `66 by 1001` trace matrix. All 66 residuals must
vanish exactly. Adding one unit to the `z^4` coordinate is the trace mutation and
must produce a nonzero trace residual.

## Independent target route

1. Enumerate the full degree-8 doubled-weight `(8,0,0,0,0)` basis. Its dimension
   must be 222.
2. Assemble all five exact simple-root raising blocks from exterior replacement
   signs.
3. Row-reduce the stacked matrix modulo 1,000,000,007 on the GPU. Its rank must
   be 221.
4. Rationally reconstruct the one-dimensional kernel, clear denominators, divide
   by integer content, and choose positive first nonzero coordinate. Verify every
   raising residual over the integers.
5. Descend four times by the first compact lowering operator to doubled weight
   zero. Enumerated block dimensions are 2,208, 9,376, 21,184, and 27,640.
6. Apply the exact zero-weight Casimir filters `(C-20)` and `(C-48)`, where each
   `C-e` action is evaluated as `2 sum_r F_r E_r - e` through 20 streamed
   long-root weight blocks. Primitive-normalize after each factor.
7. Only now compare all 27,640 coordinates with `SCALP4S1`.

The final comparison must be exact. A factor-two target mutation and a global
sign reversal must both be rejected across the complete 27,640-coordinate block.

## Arithmetic and execution boundary

All representation arithmetic, rank discovery, reconstruction, descent,
Casimir filtering, traces, comparisons, and mutation checks execute on the GPU.
The host only binds inputs, launches kernels, writes payloads, hashes artifacts,
and seals four modes under the shared GPU lock. No dense ambient exterior tensor
is allocated.

Passing this gate fixes the source-target scalar and sign. It opens, but does not
itself execute, the separate `935 by 935` join gate.
