# The frozen metric gauge lifts fail boosts, and the source trace can be typed correctly

19 November 2026. Scope: the independent Lorentz scalar (\Psi), the Pauli-Fierz gradient, and the frozen first local metric and (X_2,X_5) blocks. The full corrected physical operator is not yet assembled.

The [exact first-order solve](physical-fk-first-local-hook-gauge-20261119.md) gives one lift per standard metric gradient. In the basis with (\delta h_{ab}=p_a\xi_b+p_b\xi_a), the scalar slot is exactly

\[
\delta\Psi=-\frac{1}{9}\sum_b p_b\xi_b.
\]

The target tensor identifies both (p) and (\xi) as covectors. Their invariant bilinear uses (\eta^{ab}), not the Euclidean diagonal. A rational proper boost with diagonal (5/3) and cross entries (4/3) takes the case (p=e_0,\xi=e_i) from (\delta\Psi=0) to (\delta\Psi=-40/81). The actual metric gradient transforms correctly in all ten tests. This is not a spinor-sign convention in a test of a single component: it is an obstruction in the independent scalar slot of the **unique** lifts. No new choice of four-form or gravitino can make these particular frozen lifts Lorentz-equivariant.

## The relative typing error and the replacement source section

An independent exact dictionary checks all 55 Lorentz generators on the literal Majorana payload. The flat (C\Gamma^a p_a) derivative bracket and the raised (\Gamma_{[I]}C) bilinears require the lower spinor representation. The frozen (H) gamma trace is written for the fundamental spinor. Its 320-dimensional kernel is stable under spatial rotations acting in the lower spinor representation, but all ten boosts leak into the trace, with rank 32 in each case. This explains why the previous spatial-rotation tests could pass.

The charge-transported trace uses (\Gamma_{a,*}=C\Gamma_aC^{-1}=-\Gamma_a^{\mathsf T}) and (P_*=CP_{320}C^{-1}). The exact dictionary certifies this projector's rank 320, idempotence, and closure under the lower-spinor action of all 55 generators. The two mixed gamma factors in the old relative trial are precisely those from this typed projector. It is unnecessary to re-conjugate the derivative labels, which already have lower spinor variance.

The separate Rust source section `canonical_dual_physical_frame_representative` implements this transport. It reproduces all eleven exact metric gradients with the scale (p_a\Xi^a/11) for contravariant (\Xi). Its source columns agree with the relative dual formula used by the full prior GPU hook proof. A new direct Rust check also passes 165 ordered-PBW hook slices. The frozen section and its evidence remain unchanged.

This supplies a Lorentz-consistent starting point for the corrected metric and hook blocks. It does not identify the physical four-form, settle the gravitino and spinorial torsion normalization, prove the full (FK=0), or certify physical irreducibility. Higher formulae and their gauge and Euler identities must use the typed convention consistently; the certificates of the old section cannot simply be relabeled.

## Receipts

- [Boost obstruction](../results/fk_eq40_20261031/physical-first-local-hook-rank-20261119/first-metric-gauge-boost-obstruction.json), SHA-256 `84286d6266d0d78044b7c4b33daae544708de6c0d7e2f5342bc9438108c52ebb`.
- [All-generator dictionary](../results/fk_eq40_20261031/physical-first-local-hook-rank-20261119/relative-spinor-boost-dictionary.json), SHA-256 `c3631822659db0d782400a18d3d1df3291a0943acc1147a7dc170d180a942b11`.
- Direct Rust control: `cargo test --bin adinkra-codespace dual_typed_source_section_reproduces_metric_diffeomorphisms_and_hook_canaries`.

The [typed strict-potential continuation](physical-fk-dual-typed-strict-potentials-20261119.md) now carries the corrected convention through the four-form descendant and standard gravitino Euler maps. It preserves the frozen obstruction and gives a separate auxiliary-extended component-jet construction.
