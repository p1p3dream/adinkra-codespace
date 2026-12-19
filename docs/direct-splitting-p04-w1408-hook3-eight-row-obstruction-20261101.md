# P04: the single W1408 hook3 repair is excluded, historical step

**Withdrawn conclusion, 1 November 2026:** The old-gauge RHS omitted the second ordered orientation of off-diagonal symmetric hook1. The claimed nonzero separator RHS becomes zero. Source-column and covariance checks may remain useful, but this note does not establish an exclusion. See the [correction](direct-splitting-p04-symmetric-hook-rhs-correction-20261101.md).


**Superseded as the last gate:** the subsequent [complete first-jet exclusion](direct-splitting-p04-w320-s32-w1408-firstjet-exclusion-20261101.md) includes all W1408 channels, S32 and W320 in the same frozen-arrow/gauge class.

The W1408 hook3 source that broke the previous W320 plus S32 separator is real, but it does not complete the archived old-three-form reverse equations. One additional form1-copy0 reverse row, with auxiliary input index zero and source charge 31, closes that one-column route.

An **eight-row exact separator** uses the new form1 reverse row, five previously selected rows, and the prior form2 and hook1 reverse rows. Its weights, in receipt order, are `1, 1, -2, 1/2, -1/2, -11, -1, -6`. It annihilates all **87 W320 raw columns plus the one W1408 hook3 column**, but evaluates to **1,372,140** on the archived right-hand side. Exact source/augmented ranks are **7/8**, with matching ranks at three primes. The new form1 row was independently rebuilt from pinned gamma permutations and archived BF bytes; the decisive W1408 gauge cell at seed 18 was separately replayed by the projected-unit adjoint route. A coefficient mutation breaks the identity.

The earlier 35 selected rows become consistent after adding this W1408 column, but that finite success is superseded by the new eight-row contradiction. This excludes **only the specified single hook3 source-return channel added to the W320 outer envelope** with frozen arrows and gauge. It does not exclude arbitrary combinations of the full 32-channel W1408 first-jet envelope, the S32 plus W1408 combination, changed arrows or gauge, higher derivative degrees, other parents, or irreducibility.

The next useful calculation is to evaluate the new eight-row separator on every W1408 first-jet Hom channel. If it annihilates the complete W1408 envelope, this gate extends; if not, the surviving columns define a smaller exact joint system to stream through the gauge and reverse rows.

Evidence: [exact eight-row separator](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w1408_hook3_eight_row_obstruction_v1.json) SHA `800e1fd0da658ef0c213fdef802de244ee928b7fdec43b41603d4a7f15298e87`; [independent physical-row and arithmetic replay](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w1408_hook3_eight_row_independent_v1.json) SHA `33366448560115f494d02f61c0c165ab393e82fa685377cd9039fa3482a283e8`.
