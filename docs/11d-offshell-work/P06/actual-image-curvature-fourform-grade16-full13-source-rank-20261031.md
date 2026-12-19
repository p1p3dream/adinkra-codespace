# Grade 16 four-form: complete regular-source rank

October 31, 2026. **Status: complete source-constraint calculation for the homogeneous grade 16 strict polynomial regular-G4 category. The physical-null selector remains open.**

The exact Koszul presentation gives 13 regular relation-descending channels at grade `g=theta−2q=16`. Seven are the typed geometric `Z3(i_p A)` or `Z4(p∧i_p A)` Lefschetz descendants at theta levels 18 through 30. Six further channels are the second theta18 `00100` copy, two theta22 `20100` copies, two theta24 `20010` copies, and one theta26 `20100` copy. The theta18 geometric payload is exactly eight times archived `00100` copy2 on all 6,006 masks; copy1 supplies the independent line. The other copies are exact highest-weight/Lefschetz/PBW descendants with nonzero longitudinal field projections, up to separate nonzero Hom scales.

All 13 payloads were run at nonnull `p=z` on a longitudinal Spin10 120 highest input through the optimized sparse GPU stream. Normal, replay, memcheck and synccheck output bytes match for every column; sanitizer reports have zero errors. A one-coefficient mutation changes each output. The source constraints `M_σ,N_old` and `Fhat` were joined over exact integers without a dense ambient matrix.

| Branch | Constraint rank | Constraint kernel | Joint `C_σ+Fhat` rank | Constrained longitudinal image rank |
|---|---:|---:|---:|---:|
| `σ=+` | 3 | 10 | 7 | 4 |
| `σ=−` | 3 | 10 | 7 | 4 |

Each branch covers 60,612 nonzero-support constraint rows and 69,658 joint rows. The two integer kernel bases differ by a sign in one vector involving the extra theta18 `00100` line; equality of their dimensions does not imply identical coefficient subspaces. Spin10 irreducibility of the transverse three-form 120 and nonnull orbit density extend each exact highest-input source identity over the specified polynomial family. The image-rank statement is for the longitudinal 120 test and is not asserted as the complete four-form image rank.

On the common regular null parameter `A'=w1∧(v2∧v3∧v4)`, the seven geometric source jets start at height five for the even-q `Z4` descendants and height seven for the odd-q `Z3` descendants. That is only a preflight. The six additional channels need physical-scale-consistent null jets, and the full ten-dimensional constrained span needs the actual selector equation with the complete triple-Morita correction space before any grade-16 no-go or construction claim.

The complete source producer is `actual-image-curvature-fourform-grade16-full13-stream-rank.json` SHA `59d9bc3ace8824ce4d7ca1bea62ae12b08991cbfc3f90e2ec6e141874397d5bc`; its independent all-row audit is `actual-image-curvature-fourform-grade16-full13-independent-audit.json` SHA `3c62337484388019bc1c9def39eee1f938055d9a5d38ea09d8f792f70ba85000`. The geometric jet preflight is `actual-image-curvature-fourform-grade16-geometric-common-parameter-jets.json` SHA `b54e0d5ccd02283a91a9419f5b6f18784891fa73a10c8ca9bd97b935667d532c`.

This does not cover image-only descent, mixed grades, nonregular parameter poles, compensators, other parent fields, a global action, or off-shell irreducibility.
