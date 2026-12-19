# Independent audit of the grade-26 transverse A330 join

The source family has homogeneous grade `theta degree - 2*momentum
degree = 26`: q0 theta26 `(L^2/2) wedge Z(A)` and q2 theta30
`p^2 Z(A)`. At the nonnull reference `p=z=v1+w1`, `p^2=1`.
The exact q0 exterior source has 91 nonzero terms, the two-pair
binomial expansion of `L^2/2`; the archived payload uses the pinned
formal-to-derivative signed reversal.

I independently enumerated **all** degree shifts from -16 through +16
for the complete Fock state weight difference `(2,2,2,2,0)`. Only
shift +2 occurs, with exactly 1,312,584 matrix cells. Thus the GPU
stream's +2 block is the entire allowed weight operator, not a sample
of several degree blocks.

Decoding both `P06GAV1` sparse streams independently gives, for q0
and q2 respectively, 80 nonzero `Fhat` cells, zero `M_+` cells, zero
`M_-` cells and 24,128 nonzero `N_old` cells. On every sparse cell,

```
N_old(q0) = 11 N_old(q2),
```

and both sides are zero on all other cells. At cell 10607 the values
are -366080 and -33280. Consequently `q0-11q2` is in both source
constraint kernels for this complete transverse highest weight.
Its `Fhat` image has 80 nonzero cells, first cell 90876 equal to
-570240, so the constrained source does not vanish. Four execution
modes have byte-identical reports and zero sanitizer errors; the
one-coefficient mutation changes the `N_old` witness as recorded.

This is a positive **transverse Spin(10) 210** result at generic
nonnull momentum. The exact independent grade-26 Hom inventory has
four channels: q0 theta26 one `00010`, q1 theta28 one `00100`, and q2
theta30 two `00010` copies, with no q3 theta32 channel. On the
transverse 210 the q1 contraction and the second q2 channel
`p wedge i_p A` vanish, leaving exactly the tested two-column join.
The longitudinal 120 remains a separate two-parameter constraint
problem. No full unrestricted A330 map, null-DVR retention, physical
84 selector, relation descent, or off-shell formulation follows yet.

The primary receipt is
`actual-image-curvature-fourform-grade26-transverse-join.json`,
SHA-256 `d93040a53103cfcad65631bb4a3cb308f8acb498d89416d9aa95d53576ff3352`.
The exact Hom inventory is
`actual-image-curvature-fourform-grade26-hom-independent.json`,
SHA-256 `68757fdd19b9bdc7ba1e24b1fb7af41d2ff70390c91df6160e9d711691bdddab`.
