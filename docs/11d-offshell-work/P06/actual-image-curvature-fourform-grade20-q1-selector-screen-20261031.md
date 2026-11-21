# Grade-20 four-form q1 screen: selector claim withdrawn

The regular four-form relation is `ker P_G = ker i_p` over the polynomial or null-DVR source ring. The unique `q=1`, `theta=22`, `00100` map

`A -> (L^4/4!) Z_3(i_p A)`

therefore descends to the old curvature module. A pointwise test against the additional nonliftable null-kernel components would incorrectly discard it.

The exact longitudinal source has 2,002 terms with maximum coefficient 8. Its GPU evaluation used four byte-identical normal, replay, memcheck, and synccheck modes, with zero sanitizer errors. Adding it to the four explicit `P_G`-composition columns gives exact `C_+` and `C_-` rank 3 on all membership rows. An integer kernel basis in column order `(q2 theta24, q3 theta26, q4 theta28, q5 theta30, new q1 theta22)` is

`K0 = (-3,-10,24,154,0)`, `K1 = (43,-62,52,0,22)`.

The two constrained images are **not** proportional. On 544 of their 548 nonzero longitudinal Fhat cells, `3 Fhat(K1)=67 Fhat(K0)`. On four cells the ratio is `-65/3`; at cell 892950 the respective values are `-7,983,360` and `172,972,800`. Thus the new source line produces a second image direction. The exact all-row join and independent replay are bound in `actual-image-curvature-fourform-grade20-q1-five-column-join.json`.

The previous physical-selector conclusion from `actual-image-curvature-fourform-grade20-q1-h3-selector-span.json` is **invalid**. That diagnostic used `A(s)=p(s)∧B` as the parameter input but evaluated the four `P_G`-composition terms as if their input were already the curvature. In fact `P_G(p∧B)=s(p∧B)`, so those terms were missing a factor of `s`. Its two-column matrix is retained only as raw PBW arithmetic; the receipt is marked `passed:false`.

The correct next selector test must evaluate every grade-20 channel on one common parameter input, for example `A'=w1∧B`, for which `P_G A'=(1/2)p∧B` and `i_p A'=(1/2)B`. The separate q3 `20100` channel also requires its field-side source on that same input. No selector verdict for the five- or six-channel grade-20 family follows yet. The exact nonnull rank and image-independence results above remain valid.
