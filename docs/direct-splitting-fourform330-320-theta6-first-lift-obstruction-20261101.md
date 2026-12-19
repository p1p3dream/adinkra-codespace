# Four-form 330: scalar obstruction for the degree-six leading first lift

## Statement and category

Fix a nonzero null momentum in the sealed Spin(9) frame. Let `A` be a four-form-valued superfield satisfying the strict first-derivative constraint

```text
P320 D A = 0,
```

where `P320` is the gamma-traceless vector-spinor projector. Consider a local source whose first nonzero theta coefficient has degree six. Its Spin(9)-scalar degree-six coefficient is `a6`; the degree-eight correction is `a8`. Write `d0=P320 ∂θ` and `d1=P320(p·θ)`. The first two equations are

```text
d0 a6 = 0,                 d1 a6 + d0 a8 = 0.
```

**Result.** These equations force the Spin(9)-scalar degree-four image of `L330 a6` to vanish. Thus no degree-six-leading source in this strict 330-parent category can retain a nonzero leading scalar through its first nonzero-null-momentum lift. This excludes neither higher-leading sources nor nonanalytic or momentum-pole corrections, and says nothing by itself about `C_sigma`, `Fhat`, a physical quotient, or universal irreducibility.

## Exact proof

The complete Spin(9)-scalar degree-six source inventory has 105 channels. The selected degree-five target matrix has exact rank 82, certified by a 23-vector rational kernel with zero residual on every selected row and a rank-82 minor. Denote its kernel by `K23`. The full `d0` kernel is contained in `K23`; equality is not needed. The [selected-kernel receipt](../results/direct_splitting_fourform330_d1_20261031/theta6_selected_kernel.json) has SHA-256 `f29a2293a3eaf2ddf68ead106d72387192c83ffc7c1d167ca16f878e01778e79`.

The invariant degree-four scalar target `Λ⁴(16⊕16)` has dimension two. Two actual `L330` images are invariant under all 36 Cartesian Spin(9) generators, and their readings at theta masks `417792` and `245760` form

```text
[ -1408      0 ]
[ -2816  12096 ],       determinant = -17031168.
```

Consequently the two coordinate functionals `L1,L2` detect every invariant scalar `L330 a6`. This is checked by the [target-basis receipt](../results/direct_splitting_fourform330_d1_20261031/theta4_scalar_target_basis.json), SHA-256 `13bb43870f712820ea4781a042dc8985432f4efcaf0a6bcc5a8ff10ad4652e7b`, and an [independent B4 character, Lie, and coordinate audit](../results/direct_splitting_fourform330_d1_20261031/theta4_scalar_target_independent_audit.json), SHA-256 `fc5bd2e9b472d0a1979b4695e61b4ce667fe0155ff87bedfc8e1682db8416b8d`.

Two integer functionals `λ1,λ2` on selected degree-seven projected-target rows annihilate `d0 a8` for **every** degree-eight Spin(9)-scalar source. The 212 source channels at radical degrees 2 through 5 are checked by exact source action. The other 68 channels have radical degrees 0, 1, 6, 7, 8, with counts `3,15,32,15,3`; ordinary theta deletion sends radical degree `k` only to `k` or `k-1`, while both functionals use only target radical degrees 2, 3, 4. This proves their zero response on the selected rows, not zero full image. See the [two-separator receipt](../results/direct_splitting_fourform330_d1_20261031/theta8_two_scalar_separators.json), SHA-256 `411948bc68bd1be876db8a7d2165426b1616d741c171c92001ff0e3b9fc4613c`, the [first](../results/direct_splitting_fourform330_d1_20261031/theta8_exact_separator_independent_audit.json) and [second](../results/direct_splitting_fourform330_d1_20261031/theta8_second_separator_independent_audit.json) independent original-transport replays, SHA-256 `9511e5c3c42772b8124adbe4d70f8ff57d83b80817b106c42cd3bf4c96988fbd` and `6c68528370fcd9b42a45c7ebafeddab274d3d0bc20683652d965b0c7c3a31c41`, and the [independent 68-channel support audit](../results/direct_splitting_fourform330_d1_20261031/theta8_omitted_support_independent_audit.json), SHA-256 `14c09d5bf6113cac8a87dcadecacb6ce4f09c2e207e090cf41ae3f2993cefce8`.

Direct integer pullback through the original degree-six source transport gives, on **all 23** vectors of `K23`,

```text
λ1(d1 a6) =   470869199954385984 L1(a6) +  462790244140008192 L2(a6),
λ2(d1 a6) = -1517112256597539840 L1(a6) + 1517112256597539840 L2(a6).
```

The coefficient determinant is `1416466186123650940143274296823971840`, nonzero. The [independent all-105-column/all-23-vector pullback](../results/direct_splitting_fourform330_d1_20261031/theta8_two_separator_theta6_pullback_independent_audit.json), SHA-256 `837339d8e23e434027f96718b81fafb2870e0f007001f7e053a461f0dc856c01`, reproduces both relations without reading selected degree-seven image payloads. The two direct pullback receipts have SHA-256 `2d3b27d69f0ccbdd1de01cbe4822ce90891814d5d986dbf52363496bad1ee96a` and `6005027237510be799ce9df66dae273c8eb3b041a54d21630245f7c056`.

If `d1 a6+d0 a8=0`, applying both `λ` rows yields an invertible two-by-two system for `L1(a6),L2(a6)`, so both vanish. Since `ker d0` is contained in `K23`, the conclusion holds for every full-symbol solution, despite `K23` being only a selected-row kernel. A non-singlet source cannot contribute to the singlet output or cancel these singlet equations because all maps are Spin(9)-equivariant.

## Certification boundary

The physical source adapter uses the corrected primal `R·J` spinor transport, not the earlier dual-in-primal map whose impossible ranks were withdrawn. Per-batch dyadic denominators, Gaussian-integer projected action, and conservative source/output accumulator bounds below `2^53` are recorded in the [numeric bounds receipt](../results/direct_splitting_fourform330_d1_20261031/theta8_numeric_bounds.json), SHA-256 `3a4b5ff09c7b0bd8443df4704b5823712caf42de2fdc70f83862fd195e1afdb3`. The two independent separator replays use exact Python integers and include coefficient mutation controls.

The result is a **first-lift obstruction** for the degree-six-leading scalar channel of this particular strict projected-D constraint at nonzero null momentum. It is not a complete kernel calculation. Higher-leading degree eight and beyond, other constraints or parents, nonlocal momentum poles, and the intrinsic `Fhat` image/odd-16 quotient remain open. A finite symbol-complex regularity certificate would be needed to end the higher-grade ladder without more exact tests.
