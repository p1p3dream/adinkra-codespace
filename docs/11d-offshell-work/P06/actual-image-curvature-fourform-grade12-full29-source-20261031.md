# Grade-12 four-form: complete regular source screen

**Status:** complete normalized-nonnull source and image rank for the homogeneous grade-12 strict source-level regular-G4 family. The physical-null selector remains open.

The finite Koszul presentation gives 29 regular source-Hom channels, with momentum-degree multiplicities `2,3,6,5,6,3,2,1,1` for `q=1,...,9`. Nine geometric and 20 nongeometric longitudinal sources were exported with exact Clebsch, cyclic, formal-degree and mutation controls. The final six are three `q4 θ20 20010` copies, two `q5 θ22 30010` copies and one `q5 θ22 40100` copy. The three `q4` copies are independent; the fourth archived theta copy is proportional to the third after Lefschetz lift.

At normalized nonnull `p=z`, exact sparse GPU streams give, in **both** constraint branches:

| Test | Rank | Kernel/image dimension |
|---|---:|---:|
| `C_sigma` on all 29 source columns | 3 | kernel 26 |
| Joined `C_sigma` and `Fhat` rows | 7 | constrained longitudinal image 4 |

The join checks 60,612 constraint rows and 69,658 joined rows per branch. All six last-source streams have byte-identical normal/replay/memcheck/synccheck outputs, zero sanitizer errors and a detected one-cell source mutation. An independent all-row parser reproduces the ranks and integer kernels.

This is **not** a physical-null selector result. Nonnul longitudinal image rank does not determine intrinsic `s`-adic specialization, and neither mixed grades nor image-only gauge descent is covered. The common null parameter for the next test is `A'=w1∧(v2∧v3∧v4)`, with `i_p A'=B/2` for `p=v1+s w1`.

## Exact receipts

- Source inventory: `actual-image-curvature-fourform-grade12-regular-hom-inventory.json` and independent audit SHA `9677e693f2046a5af94be89a410eca6b923089e1a312bc7ab56fe496bd02fbe2`.
- Final six typed manifest SHA `1d3253b60a6067589cadeffe404bdaee266fa9777c38af09213621a6da6746f3`.
- Complete producer all-row rank SHA `db6f7dc3a615befc57b4e5a6853c6d089f94ba10d779f53e107a3135daff63ff`.
- Independent all-row audit SHA `4fb4f74e5fc69dc9732bcfb4afcca0de21f87d611d2269d6315cad793017aac2`.
- Final `q4` three-copy source audit SHA `533442d60d41cfdbb1234ea86d9c50fdf7944e15219b406d95443b7ef4c02206`; `q5 30010` audit SHA `cdf7d262cc6c1184422069624c412fa4a916c0de429d4151f8128aa9e04cd171`; `q5 40100` audit SHA `5d6d6935b52af074f68a7bb5156be7a672a3aa050bb5559f23be9147306710c5`.
