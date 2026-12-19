# Grade-10 four-form: height-zero hook diagnostic, inference suspended

**Status: INFERENCE SUSPENDED.** The literal source and operator row are audited, but the published uniqueness premise relied on an incorrect s-dressing height bound. No grade-10 selector coefficient exclusion follows from this note.

The exact regular-G4 Hom inventory has **38** homogeneous grade-10 source channels across 25 irrep rows. The old Hom receipt reports primitive `q6`, `θ22`, Spin(11) type `40010` as the unique possible height-zero channel, but its displayed bound adds `2*s_power` after momentum degree `q` already includes that dressing. This double counts the explicit `s` factor for other channels. Their actual first jets must be checked separately. No strict regular correction has negative selector height.

The primitive `40010` channel is correctly typed in `H5(V)⊗Λ³(V)`, followed by contraction `i_p A`. Its B5 `θ10` highest seed has weight-space rank `45/46`; the `θ22` highest support is 34. The field highest seed is an alternating four-term tensor. Exact B5 lowering counts `(4,4,4,5,5)` give 182 final paths and a nonzero opposite invariant pairing `+2352` with the physical `z⁵⊗(v1∧v2∧v3)` component. The normalized D5 descendant has 57,406 terms and cyclic formal degree 10, phase `−1`.

On the common regular parameter `A'=w1∧(v2∧v3∧v4)` with `i_p A'=B/2`, the height-zero split jet has 34 terms. Exact forward rotor transport gives 34,816 unit-Fock terms. The complete operator order, right Q on the input, then the source map T, then left full-PBW Fhat, yields the literal row

`input 32389 → output 28566 : +473932800`.

An independent implementation reassembled the source, rotor and full PBW row, and a one-coefficient mutation changes the row by `+21120`. The earlier conclusion that this coefficient must vanish is **withdrawn** until all other possible height-zero source jets are excluded by an exact corrected inventory. The nonzero literal row remains a valid one-channel diagnostic.

This does not establish a grade-10 coefficient exclusion, the `C_sigma` kernel, a dimension drop within that kernel, or a family-level selector obstruction. The other 37 source channels, higher selector heights, mixed grades, poles, changed parents and off-shell existence remain open.

## Receipts

- [Complete abstract Hom and height inventory](actual-image-curvature-fourform-grade10-regular-hom-inventory.json) SHA `6ae7105904d6a4781cff3319cede911b4a40d362ca82703fc44790ff1e6d4bf7`.
- [Highest seed](actual-image-curvature-fourform-grade10-q6-theta22-40010-highest-preflight.json) SHA `b2ed600fde8e81bd456eda04a56e0ea17fdc09063e4b1e70d8de432c7740eaed`; [field pairing](actual-image-curvature-fourform-grade10-q6-theta22-40010-field-pairing-preflight.json) SHA `deb412f626a193f6e0224ac0c9a59feb444baa993b4d7d9c08f5d0f0f3b825fc`.
- [Longitudinal cyclic source](actual-image-curvature-fourform-grade10-q6-theta22-40010-longitudinal.json) SHA `9825c00545c3e6eef0f01b168eaf2171b5edc807b228e4b0190b0639a1987237`; [common height-zero jet](actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-filtered-jet.json) SHA `588c470a6edf9271134461f3d03b07ff8aaed5c7d6f51bd3dbb9337ca7a94401`.
- [Producer selector gate](actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-selector-gate.json) SHA `60293535214a176bf7e9e3533780d3977eaa574017d26a64209fd2ff029dd671`; [independent replay](actual-image-curvature-fourform-grade10-q6-theta22-40010-h0-independent-audit.json) SHA `fd61f45db578d6f6080ec340dbe527ca15044097156ba2859f26e8393b342f37`.
