# Grade-22 four-form: complete ambient first-selector row

October 31, 2026. The homogeneous grade-22 strict regular four-form source family has one constrained-source line. On the common regular parameter (A'=w_1\wedge(v_2\wedge v_3\wedge v_4)), its first nonzero geometric selector target is the Spin(9) highest type (768) at height (h=2). The corrected cyclic order is right charge, source operator, then left curvature projector. Its literal unit-Fock cell is input 54817, output 26898, coefficient (+93,265,920).

The previous attempted correction exclusion was invalid because it omitted the third Morita spectator and mixed split and unit Fock bases. The replacement checks the **entire ambient** (h=1) correction space, without imposing (C_\sigma). The regular filtration has (h=N+2\operatorname{ord}_s), so (h=1) forces radical degree (N=1) and (s)-order zero. The active Morita factors each decompose as (44\oplus84\mid128). Exact Spin(9) character decomposition gives 20 highest type-(768) lines:

| Left physical factor | Right spectator | Highest lines |
|---|---:|---:|
| 128 | 128 | 10 |
| 84 | 84 | 6 |
| 84 | 44 | 2 |
| 44 | 84 | 2 |

Every other sector has zero multiplicity. The 20 lines were exported with physical representative and radical spinor phases, the right covector (C_FJ^{-1}h), and the audited (U_{\rm phys}) split-to-unit transformation. **All 20 produce the zero split ket on literal unit input 54817, before applying the curvature projector.** Each sector has an independent replay. Positive split-input controls show that the tested operators are not identically zero.

The geometric target is a pure highest (768): the physical (84) highest (v_2\wedge v_3\wedge v_4) tensored with the transported radical (16) highest has doubled weight ((3,3,3,1)). The curvature projector is Spin(9)-equivariant. If an ambient correction mapped to this target, Spin(9) semisimplicity would provide a highest type-(768) correction mapping to it. The complete 20-line basis has zero column on input 54817, while the target has the nonzero row above. Hence the required first-selector preimage does not exist even in the unconstrained ambient (h=1) module. The uncertain null-DVR liftability and (C_\sigma) kernel cannot restore it.

**Scope:** this is a first-selector obstruction for the single tested homogeneous grade-22 strict regular-G4 source line. It does not exclude other grades, mixed-grade maps, image-only descent, a different parent, or a different off-shell construction. The generic-nonnull source and image results remain separate.

Producer: `actual-image-curvature-fourform-grade22-all20-ambient-n1-selector-row.json`, SHA `1a7aa790f46353ef5dd010ae18cf3276b095431e5766e66a4b83718abb5402f7`. Independent row replays: physical128 SHA `addbe045b3361bef8af3972db71916b2fe83c5affb356544b3bfadea26c81a15`, physical84 SHA `03fb6701955f9e3732af88cb94e6dfe234866428a5a35c9882c96088df1fe902`, physical44 SHA `fba558833fbb0e824cd2e0646a3decca0866a00ff71b040b88160be50ce5c414`. Independent full ambient character SHA `3c43056886007108a06a0e545eac3dca28c4261672fbe67b6c82083a5cca5d29`. Independent combined proof audit SHA `04019d2d880e2a399d635a3e8700224a914af1d7c94a46fac605351569586c5f`.
