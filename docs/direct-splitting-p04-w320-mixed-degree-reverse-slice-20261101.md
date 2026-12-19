# P04: mixed-degree W320 reverse-cross slice

**Historical intermediate step.** The subsequent [exact 87-column joint separator](direct-splitting-p04-w320-mixed-degree-raw87-obstruction-20261101.md) excludes this mixed-degree W320 repair once selected gauge and additional reverse rows are imposed. The reverse-only identities below remain valid at their stated slice; they are not a surviving construction.

The separate degree-one-source/degree-zero-return and degree-zero-source/degree-one-return W320 repairs fail in the fixed archived diagram. Their sum must be tested separately: a separator for either isolated path need not annihilate the other path.

At `p=e0`, fix the old spatial A3 output `(3,4,5)`, but run **all 32 source charges, 32 return charges, and 165 form3 inputs** for each of the two auxiliary form3 copies. Each copy gives 168,960 exact rows. The candidate columns are six raw degree-one auxiliary-to-W320 Clifford orders followed by the degree-zero `BF_old P320` return, plus the two spatially active degree-one returns following the unique constant form3-to-W320 source. The old reverse-cross column lies in the candidate span on every checked row.

For form3 copy0, with the old column multiplied by eight, a particular exact identity is

`(-3 C0 - 33 C1 - 75 C2 + 6 C6) / 11 = 8 BF_old Y_old`.

For form3 copy1 the corresponding identity is

`(45 C0 + 63 C1 + 45 C2 + 126 C6) / 22 = 8 BF_old Y_old`.

Here `C0...C5` are the degree-one-source/degree-zero-return columns and `C6,C7` are the constant-source/degree-one-return columns. Both identities were checked coefficientwise over all **337,920** rows at the chosen old-A3 output. The copy0 candidate and augmented modular ranks are both four, with a nonzero exact four-by-four minor **-34,848**. This is a positive reverse-only fit on a deliberately bounded slice, not a full construction. In particular, no gauge condition, other old-boson output, other auxiliary irrep or mixed-degree closure equation has been imposed.

The displayed particular fit **fails** one fixed old-gauge seed: new source charge zero, old auxiliary charge zero, gauge spinor 14, return charge zero, spatial output `(3,4,5)`. The archived old path sums to zero across all active irreps on this row, while the new form3-copy0 path contributes `9/2` and copy1 contributes zero. Other solutions in the reverse-fit affine space and other auxiliary-irrep channels could cancel that one gauge residual. The later 87-column joint separator linked above closes the specified mixed class using a stronger combination of rows.

The first complete linear outer envelope for that test has **87 columns**: the archived 69 raw degree-one auxiliary-to-W320 source channels followed by the unique degree-zero return, and `9 x 2 = 18` products of constant auxiliary-to-W320 source channels with the two spatially active degree-one returns. The nine constant source channels are one for each of two form1, two form2, two form3, hook1, hook2 and hook3 copies; the scalar channel has none. A separator against all 87 would be a strong fixed-arrow no-go even for multiple W320 copies. A surviving vector would still require factorization of the product coefficients, gauge descent beyond the selected rows and higher-degree closure checks.

Evidence: [copy0 all-charge identity](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_a3_mixed_reverse_form3_copy0_slice_v1.json) SHA `4a85b608ab770e4197de46fef022c45ab1a3ef3d423d69277472395f4f94bfa9`; [copy1 all-charge identity](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_a3_mixed_reverse_form3_copy1_slice_v1.json) SHA `e453844ff1c53220740ac30acd1cb43156e3700350c2f0f6cb979e4120660ccb`; [particular gauge probe](../results/direct_splitting_p04_form23_two_arrow_commutant_20261101/w320_a3_mixed_reverse_gauge_probe_v1.json) SHA `0032dddad3fd025accec804ef5e6ced8b898ef504379b181a6960db132b9c55b`.
