# The simultaneous 1408 span also fails

This does **not** follow by combining the isolated-line conclusions
of [THREE1408](THREE1408.md). The joint kernel on the parity ray
needs its own witness. Use the same row order and assumptions.

Write x for mask 31 and y_ij for the two-bit spin mask. In the six
terms k of [LAST1144](LAST1144.md), replace each x z_kl by the raw
cubic x² y_kl. Call this vector r. Its 1408 projection is a common
nonzero multiple of k. Indeed the grade-nine top of the cubic
1408 is x times the bivector top, and the ten x² y_kl are the same
irreducible GL(5) type. At the highest pair, x z has nonzero
coefficient on x² y by the complementary-mask calculation of
LAST1144. Use the invariant compact monomial inner product. The
quadratic ideal in the cubic has grade at most 2+5=7, so it cannot
alter this conclusion.

The correction w is the literal list in [joint1408.tsv](joint1408.tsv):
integer, three decimal masks, hexadecimal theta mask in increasing
order. The joint vector is

    v = -242 r + w.

All 36 terms in w have cubic grade above nine and therefore vanish
in the cubic 1408. All 42 terms in v have theta degree 18 and doubled
weight (9,7,7,7,7), sum 37. At unit parity both independent 1408
outputs kill v. To check this it suffices to use target coefficient
grades 9 and 7 because theta has maximum 30. Descend by simple roots
with at most one short-root step. The [verifier](joint1408.rs)
checks 60 output words per row, including both wedge terms. The
first anchor has 43 nonzero entries before correction and none
afterwards; the pure 1144 anchor vanishes both times
[log](joint1408.log). The signed cancellation is an integral
ray identity since output degrees 16,18,20 carry separate powers
of the parameter.

If the combined image were free, v would lift over the whole
momentum germ by the ray criterion. Project this lift onto the
cubic 1408 and take just the pure 1144 output, which depends only
on that cubic. Its constant term in the source is a nonzero multiple
of k. The derivative obstruction of [ORDER2](ORDER2.md), section
"All outputs taken through the 1144", rules this out. No freeness
of a projected subimage is assumed.

In fact **any** additional pure 1144 outputs may be included:
their common first intermediate kills v along the parity ray by
LAST1144. This includes a single 1408 line accompanied by a
nonzero pure 1144 output. The conclusion need not extend to other
additional outputs.

Build with edition 2021, -O and -C overflow-checks=on.

For clarity, the additional outputs in the preceding conclusion
are homogeneous weight-two outputs here: a nonzero additional
pure 1144 contraction is enough to furnish the obstruction if
it is not already in the span. For other orders an obstructing
output would need its own argument, such as the sufficient
r-letter criterion of ORDER2. No arbitrary-order assertion is made.

[Independent check](audit_joint1408.rs) uses the opposite ray and
a different basis for the same tests [log](audit_joint1408.log).
Permute the five modes with their exterior signs to bring any
positive pair to the highest pair. These ten rows span the top.
Apply each of the five direct short raises to the input tensor
before these ten evaluations. They span the next tests because
the five short roots furnish the whole grade-one step under the
Levi. In the mask convention, insert bit i with the sign of the
number of already occupied bits above i (creation times parity).
This basis sees 46 entries before correction, not 43. Both residuals
again vanish and each of the 42 individual term omissions is detected.
