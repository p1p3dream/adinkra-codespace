# The last 1408 line fails: a three-term certificate

Combine this with [the single-flip test](ROTATION1408.md) to
exclude every isolated 1408 line. This concerns image freeness
at zero, not the simultaneous two-output case.

Use the same first-two maximum 22 in doubled weights, now with
(16,6,4,2,h), h=2 or 0. The cubic masks still have both first
bits. Theta now differs from 0xaaaaaaaa in exactly three of the
16 single-bit-of-the-first-two positions: each flip changes the
first coordinate by -1 and the second by +1. The possible degrees
are 13,15,17,19. The target coefficient still has third bit
positive (4 requires +1 plus 3). Its four relevant dual words in
order are empty, 4, 43, 434, recorded in the order of descent
starting at the highest functional; simple root indices start at
zero. In this note F uses x:y=1:63.

Take v in last weight 2, with cubic masks decimal, theta hex in
increasing exterior order:

    -10  (3,31,31)   eaaaaae8
     11  (7,7,31)    eeaaaaa8
    -18  (15,19,31)  eaaaaae8

All have theta degree 17. The full unit parity F kills v. Thus
v itself solves the integral ray equations by homogeneity. If
the image were free, lowering by the last simple root L at the
vertex would preserve the reduced ray kernel. Consequently

    F (L v + u19) = 0

at unit parity for some weight-0, degree-19 correction u19.
Indeed, retain the coefficient at t^((d-17)/2) in each input
degree d of a lift with constant term L v. Lower degrees have
negative order and cannot contribute. In output degree e the
relevant equation is at t^((e-15)/2). The lift need not be
homogeneous; this extracts only the required part.

On last weight 0 use the functional

    + (empty,e8aaeaaa) + (empty,eaa8aaea)
    - (4,eaaaaae8)     - (434,eaaaeaa8).

It kills the image of every one of the 46 possible u19 monomials
but reads **5376** on F L v. In particular, the witness uses the
whole allowed correction domain, not a choice of gauge fixing.
[Integer search and signed row computation](three1408.rs) gives
the ranks 12,8,22 on the restricted degree slice and records the
literal certificate [here](three1408.log).

[Independent control](audit1408.rs), [log](audit1408.log), pushes
raw input monomials through the positive words to the original highest
rows. It rejects all three sign changes in v, checks the 46 corrections
without a rank computation, and recovers 5376. It also checks seven
absolute determinant values, the corresponding correction rank bounds,
and the special 3:301 ranks of ROTATION1408. Build with Rust edition
2021, optimization and overflow checks on.
