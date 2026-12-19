# Typed audit of the 1,430-dimensional hook auxiliary

The tested auxiliary is the dual, tracefree Young hook
\(H_3^*\subset V^*\otimes\Lambda^3V^*\). Its dimension is
\(11\binom{11}{3}-\binom{11}{4}-\binom{11}{2}=1430\).
The old vector-spinor and momentum use primal vector indices. Using a primal
hook in place of the dual hook changes the Lorentz action and fails the saved
boost mutation check.

The source map is the metric-raised old vector index tensored with the
\(C\Gamma_{abc}\) spinor bilinear, followed by the Young/wedge and metric-trace
projector. Each operation is Spin(1,10)-equivariant. The return maps contract
the dual hook with the momentum, output-vector metric, and ordered Clifford
words. Every displayed word is a Lorentz intertwiner. The exact Clifford,
charge-conjugation, spin-vector commutator, and dual negative-transpose
identities were checked on all 55 generators in the independent four-form
variance audit. The hook's separate typed canary passed 440 source and 1,760
return checks over the 55 generators, including boosts. The wrong-primal
mutation failed. The abstract projector audit independently checked
alternation, wedge removal, trace removal, and \(H^2=36H\) on four basis
inputs, including a trace-bearing input.

Character decomposition gives \(\dim\operatorname{Hom}^X=1\) and
\(\dim\operatorname{Hom}^Y=4\). The four displayed return orders have a
nonzero exact minor, so they are a complete return basis. The 1,500 holdout
rows check their conversion to the frozen P04 37-coordinate basis; they are
not the proof of completeness.

Adding this hook to the earlier six form modules, the 65 and 429 hooks, and
the two archived gauge lifts raises the exact candidate span from 36 to 37.
The frozen class is therefore representable in this **bounded degree-(0,1)
composition problem**. An independent replay reconstructed all 37 frozen
coordinates exactly. The displayed coefficient matrices have ranks
\((2,2,2,1,1,1)\) on the six used irreps, requiring nine copies and 2,386
bosonic auxiliary coordinates **for that displayed decomposition**. Neither
number is a universal minimum.

This does not establish full 32-supercharge closure, component dynamics,
gauge compatibility of a full auxiliary presentation, or an off-shell
supergravity multiplet.

## Bound receipts

- Hook projector: `results/direct_splitting_p04_aux_hook3_20261031/projector_receipt.json`, SHA `9ca1cb0f38166b42b68ece0d6e84fe99321c4b4ab2b99ea2864022c07b719e9a`.
- Independent abstract projector: `results/direct_splitting_p04_aux_hook3_20261031/projector_independent_audit.json`, SHA `c79c2252af8bfb9cdd61a553e3f12858111db66a7dd29e30ddc5bd36921f8dda`.
- Typed hook canary: `results/direct_splitting_p04_aux_hook3_20261031/variance_canary.json`, SHA `afb2bb725c81d1f7a4f7ba3761f1aad46af8054b90ef0cf71f1df8793460330e`.
- Full Clifford and charge identities: `results/direct_splitting_p04_aux330_composition_20261031/variance_hom_independent_audit.json`, SHA `f12d321140ee6a59f82128d13df63cea3d0186d6e86255560742e969a7079668`.
- Independent mixed span: `results/direct_splitting_p04_aux_hook3_mixed_independent_20261031.json`, SHA `609f4c3b6234ff94abb473e2681bd1c6b1813887e666a78278ec9147016017e5`.
- Independent exact solution: `results/direct_splitting_p04_aux_mixed_h3_20261031/solution_independent_audit.json`, SHA `ec9fe7122df92de41a7335254f3cc9edddb7cf9d34758b825024fca999313992`.
