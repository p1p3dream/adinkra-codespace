# P04 fixed-arrow first-jet exclusion for S32, W320 and W1408

**Withdrawn conclusion, 1 November 2026:** The old-gauge RHS omitted the second ordered orientation of off-diagonal symmetric hook1. The claimed nonzero separator RHS becomes zero. Source-column and covariance checks may remain useful, but this note does not establish an exclusion. See the [correction](direct-splitting-p04-symmetric-hook-rhs-correction-20261101.md).


## Statement

Keep the archived P04 old-field and ten-copy auxiliary arrows and the archived old-gauge presentation. At normalized nonnull momentum `p=e0`, allow local Lorentz-equivariant repairs of total momentum degree one through any number of fermions of types S32, gamma-traceless vector-spinor W320, and gamma-traceless two-form-spinor W1408. Both degree assignments are included: a momentum-linear auxiliary-to-new-fermion source with constant new-fermion-to-old-A3 return, or a constant source with momentum-linear return. The coefficients of every source-return product are relaxed to independent linear variables, an outer envelope of any factorized realization.

**Result:** No member of that specified class satisfies the selected archived old-gauge and old-three-form reverse equations. The obstruction is an exact eight-row separator at one spatial old-A3 output `(3,4,5)`. This is a bounded fixed-arrow statement, not scalar-superfield irreducibility or a universal 11D off-shell no-go.

## Exact separator

| Selected row | Integer weight |
| --- | ---: |
| form3-copy1 reverse holdout, input index 53, source charge 24 | 6 |
| form3-copy1 reverse seed 7, return charge 21 | -2 |
| form1-copy0 reverse holdout, input index 0, source charge 31 | -2 |
| gauge seed 18 | -2 |
| gauge seed 11 | -1 |
| gauge seed 8 | 1 |
| hook1 reverse, input index 1, source charge 14 | 22 |
| form2-copy0 reverse, input index 0, source charge 14 | 2 |

The weighted row is zero on every admitted source-return column. It is **-2,744,280** on the prescribed right-hand side. In the saved rational normalization, the right-hand side is **-457,380**. The eight selected rows have exact source/augmented ranks **7/8**, independently reconstructed from their physical entries and checked at three primes. The two new reverse holdouts have pinned-gamma and archived-BF replays. The W1408 cells have a separate projected-unit adjoint route.

The complete tested outer envelope contains **773 raw columns**: 87 W320, 38 S32 and 648 W1408. Exact Spin(11) Hom counts and explicit source/return spanning certificates reduce the latter two raw families to **23** S32 and **32** W1408 equivariant channels. The W1408 source minors attain every constant and momentum-linear Hom bound on projected form, symmetric-traceless and Young-hook inputs. Its two spatially active derivative returns have an exact projected determinant `-1/45` and 330 typed Lorentz checks. The selected W1408 source basis passes 1,980 additional generator checks. A separate projected-source evaluation annihilates all 32 W1408 Hom basis columns, independently of the 648-column adjoint-unit census.

## Why the earlier W1408 escapes do not contradict this result

One W1408 hook3 channel broke the older 12-row W320/S32 separator, and it made the older 35 selected equations consistent in the relaxed linear system. An added form1 reverse row then excluded that one-channel repair. An audited form3-copy1 curvature channel broke that intermediate separator, but a further form3 reverse row produced the eight-row separator above. These are valid finite observations. The final separator annihilates the **entire** W1408 first-jet Hom space, not just those two channels.

## Boundary and next gate

The proof fixes the archived old and auxiliary arrows, gauge presentation, auxiliary representations, three listed fermion types, polynomial locality and total momentum degree one. It does not test altered arrows or gauge complexes, other fermion irreps, higher derivative degrees, nonlocal projectors, different parents, auxiliary-auxiliary closure or the full SUSY algebra. The selected old-three-form reverse and gauge conditions are necessary, not sufficient, for an off-shell formulation.

The highest-value next gate is a **minimal changed-arrow or changed-gauge extension**, selected by a representation inventory before constructing operators. Merely adding another copy of S32, W320 or W1408 at this derivative order cannot help. A higher-jet extension is a separate option, but requires an explicit finite stopping criterion before being treated as a path to irreducibility.

Evidence: [combined binder](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_s32_w1408_firstjet_exclusion_binder_v1.json) SHA `5e85f1968cde332140b6facc3be8e43d03c4ab792f1191f0106ac8a90e2b9de9`; [exact eight-row separator](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w1408_two_channel_eight_row_obstruction_v1.json) SHA `3f1709e6db2113d55d9dd294825b904642d9a74a518f643785b02b7a9d3868e3`; [independent physical-row and arithmetic audit](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w1408_two_channel_eight_independent_v1.json) SHA `67c3dc64e0d8f144445c94775b745632d856f091e9809a0692e1201282786b9a`; [W1408 source Hom span](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w1408_raw_source_hom_span_v1.json) SHA `78132c5689a317fb297929fd9aecd0b504ced80d879b8ecad53675d77ae7ab91`; [648-column census](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w1408_full_raw648_separator_v1.json) SHA `1ffac3a10a1af261cf1e990f2be303d3fe42bf26a701937b63c19f9de95bbe65`; [independent 32-basis replay](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w1408_32basis_separator_independent_v1.json) SHA `2cef0efaae954fb8c1db841d99b454767e2862a48be8d324b08ce93d400c76a8`; [S32 final separator check](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/s32_two8_separator_v1.json) SHA `1c259a0409aece49c582131c217ce1f7365182867ff57d4cd4f93c390c18acf2`.
