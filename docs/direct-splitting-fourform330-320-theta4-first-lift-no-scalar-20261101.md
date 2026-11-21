# Strict fourform330: no theta4-leading scalar survives the first lift

## Result

Fix the saved nonzero null momentum and the strict projected constraint `P320 D A4=0`. Let a regular local four-form source start at theta degree four, with leading term `A4` and first correction `A6`. If

```text
P320 partial_theta A4 = 0,
P320 partial_theta A6 = -P320 (C Gamma.p theta) A4,
```

then its leading `L330 A4` Spin(9)-scalar is zero. The statement concerns the theta4-leading component and this strict parent. It does not assert that any scalar-zero source has a full lift.

## Exact finite gate

The corrected primal source inventory has 30 invariant theta4 channels. Its complete zero-momentum projected-derivative image has exact rank 25, leaving five pure theta4 symbol directions. Direct `L330` action on those five vectors has a one-dimensional invariant theta2 image, detected by mask `2147483649`. Its coordinate values are `(0,36960,177408,-22176,0)`. The full 16-cell theta2 output was computed for each vector; the three nonzero outputs are proportional. The Spin(9)-singlet multiplicity in `Lambda^2(16+16)` is one, so this coordinate detects the complete invariant scalar head.

The saved 105 corrected primal theta6 channels are the complete invariant correction inventory. Their projected derivative was tested on 33,592 selected real/imaginary theta5 target rows. The five momentum-defect columns of the pure symbol basis were joined to them. An exact 84-pivot calculation gives joint rank 84 and a 26-dimensional kernel, with all 26 relations verified on **every** selected row. The 105 correction columns alone have rank 82, so the source projection of the joint kernel has dimension three. The scalar coordinate vanishes on every one of the 26 exact relations. More compactly, an explicit 29-row rational separator expresses that scalar coordinate as a linear combination of the selected target equations on all 110 correction-plus-source columns. Modular rank 84 at primes 65,521 and 65,537 supplies independent lower bounds. An independently ordered direct gamma-four contraction reproduced the five scalar readings from all 30 physical source channels; a changed coefficient was detected on 432 selected rows.

Any full first lift must satisfy these selected equations, so its leading scalar vanishes. Spin(9) averaging at the fixed null momentum extends the invariant-channel obstruction to arbitrary regular local corrections with nonzero singlet head.

Evidence: [complete symbol scalar action](../results/direct_splitting_fourform330_d1_20261031/theta4_symbol_scalar_kernel_v1.json) SHA `07b8a7726ea46073e2e50e056d98677774a7f0e3a6d4d018e122bbb596c543ad`; [exact selected first-lift gate](../results/direct_splitting_fourform330_d1_20261031/theta4_first_lift_scalar_gate_v1.json) SHA `9312c9f8e92ca2afd0cdfe0a4e33f7b133afa18c7faee9a1a79f438f39b6b786`; [independent full-row and direct scalar replay](../results/direct_splitting_fourform330_d1_20261031/theta4_first_lift_independent_v1.json) SHA `ed92083edf150828db4e5df76bd663865a6e0fe4674fbcfe0eaac6486fff7fc2`.

## Boundary and next gate

This is a necessary selected first-lift obstruction, not a full theta5 target quotient, a generic-null `C_sigma` result, an intrinsic `Fhat` test, a physical quotient, or an off-shell theorem. Together with the separately certified theta2, theta6, theta8 and theta10 results, it closes the **even leading degrees two through ten** for scalar retention in this strict regular first-lift class. Higher theta-leading degrees and changed parent constraints remain open. The next direct test is theta12, unless a finite regularity or duality argument covers it without a large new matrix.
