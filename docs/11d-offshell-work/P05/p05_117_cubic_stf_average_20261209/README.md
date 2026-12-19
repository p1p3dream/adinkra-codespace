# Standalone 117: cubic reciprocity on the reconstructed edge

**Result.** The complete cubic trace-free coefficient in the marked 256-state basis is **b₃=1/7** over the rationals. The calibrated paired entry [out 6, in 9] is **−4/7**. Thus no scalar cubic continuation of the beta pairing makes this overlap reciprocal through third order. This tests the two specified chart sections and marked retracts, not every pairing, presentation or global action.

## What the test contracts

The pinned inputs in [INPUTS.sha256](INPUTS.sha256) identify the actual positive equation seed, the signed detector, the Clifford packet, the transported opposite equation and the cubic preflight. No lower-order physical calculation was repeated. The native seed variable is the positive geometric normal. The restored vacuum and opposite detector are the conjugate pair, not two copies of the positive arrays. The phase on a homogeneous word is i^(2c−j−h). On the order-k input and the count-five output their counts differ by 2k: the phase ratio i^(4k)=1 also for k=3. Both sides use the same transport, and the signed adjoint preserves grade four. See the [216712-coefficient opposite certificate](../p05_117_opposite_second_normal_transport_20261209/README.md) and the [adjoint calibration](../p05_117_third_normal_discriminator_20261209/adjoint/README.md).

After the count cut and the pure grade-four trace, four left theta letters and two axis-bearing spectators remain. The nine cases by seed order k have left-down counts {1,2,3}, {2,3,4}, {3,4}, {4}. Enumerating all assignments of the remaining down and up letters to lambda or right theta gives 30 splits per node. These are coefficients in the factored order: the full bivariate left and right theta generators commute, not each separately colored pair. For the native signed derivation, alternate contractions, factors of 1/2, shuffle factorials and compact root ordering, see [production](production/README.md), the [preflight](../p05_117_third_normal_discriminator_20261209/spectators/README.md), and the saved source. In particular, merely multiplying four sorted radical letters misses the terms from conjugate-label pairs.

The pulled four-form is stored over 1024. The common four left halves and the physical squared radius −2 enter the producer exactly once. The resulting contraction is homogeneous quartic in the probe coordinates. With signed diagonal metric q=(1,−2,2,−2,2,−2,2,−2,2), the coefficient of x_i²x_j² is [F(e_i+2e_j)+F(e_i−2e_j)−2F(e_i)−32F(e_j)]/8. The signed spherical mean weights are 12/(99 q_i²) on the pure coefficients and 4/(99 q_i q_j) on these mixed coefficients. It is not a positive metric average.

## Result and obstruction

The trace divided by 256 of K times the third transition coefficient is **1 exactly**. The individual four rational contributions by native order are in [the exact join](production/join.json); none of them alone gives the answer. Direct four-form trace and the independent Casimir spectrum both give tr(K²)/256=7. Therefore the coefficient of K is 1/7. The negative grade-four component has the same sign before and after the graded adjoint. The calibrated one-edge K[6,9]=−2 gives the sum **−2/7−2/7=−4/7**.

Since M₁=9I and M₂=(93/2)I, their cross term is 837I. Both this term and an arbitrary cubic scalar g₃I have zero (6,9) entry. The known repair (1+18δ+174δ²)B remains valid modulo δ³, but adding g₃δ³B cannot repair the displayed entry modulo δ⁴. The independent scalar cubic measurement was conditional on b₃=0 and was not run. An attempted nonscalar repair would at least have to reproduce the trace-free term (2/7)K in this frame; whether that term is an admissible local pairing is not tested here.

The calculation uses only the nonzero-null 256-state carrier. The 583-dimensional ordinary-origin cohomology and 329273-dimensional matched-image defect are separate results. The ordinary +2 versus raw −4 normalization of the equation is unchanged.

## Independent audit and reproduction

The exact evaluator starts with the signed detector and pulls its weights back. The independent Rust evaluator propagates actual seed coefficients forward modulo 65521; backward traversal there selects support only. All 2430 split values, not just the final mean, agree individually. The first forward implementation was rejected: it dropped the alternating product's metric contractions and overflowed a signed 64-bit product while combining five modular inverses. The corrected evaluator uses a single denominator inverse and checks the alternating product on 250 literal permutation controls. Production uses exact integer numerators, not those machine-word products. Dropping or negating a saved nonzero term changes the result; see [mutations](independent/mean-mutation.log) and [the final join](decision.json).

To check the complete certificate without repeating physical work, run from this directory:

    shasum -a 256 -c INPUTS.sha256
    shasum -a 256 -c PACKAGE.sha256
    cargo run --release --locked --offline --manifest-path join/Cargo.toml -- production/nodes.jsonl independent/nodes.tsv independent/bins.tsv

The final checker reconstructs all allowed labels, forms the signed weights independently, checks every saved bin and produces decision.json. The 489-node scalar rule in scalar-preflight is a source-only fallback; it supplied no numerical input to this decision.
