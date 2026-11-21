# Handoff roadmap erratum: auxiliary-to-old closure block

Date: 2026-10-28. This note corrects a type error in the frozen implementation specification without changing that package or asserting a closure result.

`docs/11d-offshell-handoff-20261027/ROADMAP.md`, Stage D1, writes the odd transformation in old/auxiliary blocks as

```text
Q_a = [ O_a  L_a ]
      [ M_a  N_a ]
```

For `V_old` and `V_aux`, the block types are `O:old->old`, `L:aux->old`, `M:old->aux`, and `N:aux->aux`. Its printed AO equation ends in `N_b Q_a`. That composition is undefined: `N_b` takes auxiliary inputs while the old-old `Q_a` returns old outputs.

The correct auxiliary-row, old-column anticommutator block is

```text
M_a O_b + N_a M_b + M_b O_a + N_b M_a = 0,
```

subject to the same gauge/translation relation witnesses and sign conventions specified in Stage D1. The other three displayed blocks have the expected source and target types. `src/offshell11/sparse_map.rs` has an exact typed-map regression test: the corrected compositions have `old->aux` type and even parity, while `N_b.compose(O_a)` fails with `BasisMismatch` even when both bases have equal dimensions.

No candidate equations or results in this continuation used the mistyped factor. Future P07 assembly must use `N_b M_a`, not the frozen line's `N_b Q_a`.
