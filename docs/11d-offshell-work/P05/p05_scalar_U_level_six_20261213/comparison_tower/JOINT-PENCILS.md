# Two simultaneous pencils, without a separate Cartan detector

Use the [ordinary germ and strict quotient assumptions](MIXED.md).
Suppose the generic kernel is contained in the joint kernel of
a 36960 row x:y and a 4224 row r:s, in [anchor coordinates](CARTAN-COORDINATES.md),
with

    x != 0,   x+y != 0,   s-8r != 0.

Then **the image cannot be momentum-free**. This also applies with
arbitrary further strict covariant outputs, and does not assume
that G can be recovered from either row. Both slopes can vary
independently. In particular 5:1 in the first pencil and 0:1
in the second are included.

## Parameter-free inequalities

Write A,B for the pure Cartan and second 36960 anchors, C,D for
the pure Cartan and second 4224 anchors. As matrices on the
same raw highest space, these are respectively row0-row1,
row1, row0+8 row1, row1 of their respective types. We require

    (x A + (x+y) B) v = 0,   (r C + (s-8r) D) v = 0.

For each D5 weight take a coordinate slice of dimension m, where
m is the prior lower rank in [JOINT-ANCHORS](JOINT-ANCHORS.md).
We only need a rank lower bound on the original space. Thus
any choice of m columns is legitimate, even if it misses a
part of the kernel or the image. Modular pivots of the stacked
anchors select them. All remaining operations are exact over
the rationals; no slope is reduced modulo a prime.

First take the row space of the horizontal matrix [A B] on these
columns. Each element (a,0) forces a v = 0, and each (0,b)
forces b v = 0. Eliminate the two halves in both orders and
combine these necessary rows. Let H span their common kernel
on the slice. Now take the row space of [C H, D H]. An element
(0,d) forces d z = 0 for v = H z, **even if r = 0**. Only this
direction is used. If the remaining dimension is h, the
original pair has rank at least m-h: the intersection of the
actual joint kernel with the slice has dimension at most h.

[Reader](slopes36960/src/bin/joint.rs): same exact string-basis
and denominator checks as ALL36960. The disjoint parity sectors
of the doubled first weight are [even](joint-even.log) and
[odd](joint-odd.log). The [checker](check_joint.rs) confirms
100 and 66 weights respectively and reconciles every raw dimension
and every m with the character and the earlier signed ranks.
Only (4,0,0,0,0) loses anything in this relaxation, at most
two copies. The residual equations printed for that weight
are not needed and we do not count either direction as a solution.

## Why this suffices for any further restrictions

The upper bounds on X become (6,1,1,1,1,1,1) instead of
(4,1,1,1,1,1,1). Crucially, the **support is unchanged**.
The [checked character sum](check_joint.log) is still
-a-b-c-3d-e-7f-5g, so nonnegativity forces the generic
kernel to be zero, contradicting positive Tor exactly as in
JOINT-ANCHORS. No inference about nongeneric specialization
of a kernel is needed before the conditional summand argument.

Reproduce with the Cargo joint binary in slopes36960, argument 0
or 1, followed by check_joint.rs built with Rust 2021, optimization
and overflow checks. The two parity blocks are each within the
15000000 elimination bound. This result does not settle all
endpoint combinations, general mixed symbols, or unrestricted
strict 11D irreducibility modulo gauge.
