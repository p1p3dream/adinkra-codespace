# A low-degree regular mixed identity for the 429 hook parent

Date: 16 November 2026.

In the specified fixed physical-factor coupled 320 constraint with one additional tracefree 429 hook, there is an **explicit mixed source identity** on the near-null chart (p=v_1+s w_1). Its source is constant in (s), supported only in radical degrees zero and one, and has nonzero old vector/four-form and new hook components. The projected target vanishes identically over \(\mathbb Q(i)[s]\). This is stronger than a generic image-overlap count, but it is still only a projected-constraint identity, not a physical supergravity multiplet.

The primitive Gaussian-integer source coordinates are:

| Source line | Coefficient |
| --- | ---: |
| old column 0, degree zero | \(1216512i\) |
| old column 1, degree zero | \(-101376i\) |
| old column 6, degree one | \(-99\) |
| hook column 0, degree zero | \(516096i\) |
| hook column 1, degree zero | \(67584i\) |
| hook column 6, degree one | \(132\) |
| hook column 9, degree one | \(-22\) |
| hook column 10, degree one | \(44\) |

The hook degree-zero basis is the 18-scaled physical-frame basis of the [degree-zero operator receipt](../results/direct_splitting_hook_parent_320_20261116/hook429_k0_physical_operator_v1.json). The degree-one hook basis is the unscaled nine-line exact [scalar descendant basis](../results/direct_splitting_hook_parent_320_20261116/hook429_k1_scalar_basis_v1.json). Old columns use the existing complete 393-column scalar basis. This normalization matters when reproducing the numbers.

The [complete degree-zero/one null matrix](../results/direct_splitting_hook_parent_320_20261116/hook429_low_degree_mixed_null_relation_v1.json), SHA `75c6ffc0d1ef10e00c4a6863155893191f55f0c11e4d627f72333da5e70a8e4f`, has 26 target rows and 18 source columns. Exact elimination gives rank **17** and the displayed one-dimensional kernel. The old seven-column and hook eleven-column restrictions are each injective, so the kernel is genuinely mixed. Its constant-term residual vanishes on all 26 target lines. The needed hook off-diagonal blocks were checked against full physical tensors: [degree zero to one wedge](../results/direct_splitting_hook_parent_320_20261116/hook429_k0_k1_wedge_v1.json), SHA `4d3010a19b18aee660930db5ae235d06aa3767a1a8a086e8465ee0394371312a`, and [degree one to two wedge](../results/direct_splitting_hook_parent_320_20261116/hook429_k1_k2_wedge_v1.json), SHA `2a11a6a0ba65562f6074a615ce3d944190db53d07b4014a59391ed4659110e51`.

The regular derivative contributes only a constant active/wedge block and an (s)-linear radical contraction block on these source degrees. The hook [degree-one-to-zero contraction](../results/direct_splitting_hook_parent_320_20261116/hook429_k1_k0_contraction_v1.json), SHA `14328cff2ed1ed775ec3535d40f40e40476caaa978c18f18dd0d2bdb290b5604`, is a complete full-tensor check. In the displayed relation, the old first-order residual is **\(-8712\)** on target row zero, while the hook contribution is **\(+8712\)** there; all other first-order rows vanish separately. The [regular-identity certificate](../results/direct_splitting_hook_parent_320_20261116/hook429_low_degree_regular_identity_v1.json), SHA `69d1b8928c240cd6dcef5ee922f2f9b4c6e331d8780e15d9d06373bb1811af8e`, therefore verifies both polynomial coefficients exactly. No higher power of (s) occurs in this operator on the fixed basis, so the relation holds for every (s) in the chart, including the null fibre, with a nonzero old leading component.

The first physical readout screen is **negative for this particular identity at the pointwise null fibre**. The [exact active-active (L_{330}) replay](../results/direct_splitting_hook_parent_320_20261116/hook429_regular_identity_null_readout_screen_v1.json), SHA `382c2140a0ec43affa09d5466d5d1377eebafb42992d2b64aaaafaa7d8177352`, processes 107,520 exact integer contributions for each old degree-zero four-form line and obtains zero on all 128 physical even coordinates for each. A changed coefficient creates eight nonzero output coordinates. The only other old term is a degree-one vector, which (L_{330}) does not read. Since the sealed null symbol of (\widehat F(0)\) kills positive radical degrees, the displayed relation has zero **pointwise** filtered readout at (s=0).

This pointwise zero is structural for every Spin(9)-scalar source in the fixed physical-factor category: the null derivative cannot lower radical degree, and the physical even factor `44+84` has no singlet at radical degree zero. It therefore does **not** distinguish this identity from the [other four polynomial identities now found at degree two](direct-splitting-hook429-degree02-polynomial-identities-20261116.md). A generic filtered image may start at positive valuation and remain nonzero after saturation. Old source membership in (C_\sigma), a globally polynomial Lorentz-covariant section, incoming odd-16 supersymmetry descent, gauge compatibility, an action, and off-shell irreducibility remain open. The later full gamma-block and parity audit now proves the specified `Fhat L330` readout vanishes on the five-dimensional degree-at-most-two regular kernel. Higher source degrees or a different readout are required for a positive image test.
