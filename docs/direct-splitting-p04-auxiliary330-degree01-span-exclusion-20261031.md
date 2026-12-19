# P04 four-form auxiliary, bounded degree-(0,1) exclusion

Let the auxiliary field be any finite direct sum of copies of the bosonic
complexified Spin(11) representation \(A=\Lambda^4V^*\), dimension 330.
Keep the archived old-old component laws and gauge presentation fixed. Allow
every Lorentz-equivariant constant map \(X:F_{\rm old}\to A\) and every
Lorentz-equivariant momentum-linear map \(Y:A\to F_{\rm old}\). This is a
linearized correction class, not a general off-shell auxiliary complex.

The exact B5 character count gives two independent \(X\) maps and five
independent \(Y\) maps. The six Clifford-order formulas span the five return
maps by an exact minor. The 12 displayed products reconstruct all 1,500
independent selected-coordinate holdouts. The typed basis is old vector-spinor
\(V\otimes S\), primal momentum \(V\), and **dual** auxiliary
\(\Lambda^4V^*\). With these actions, all 22,528 \(X\) and 696,960 \(Y\)
\(J_{01}\) basis covariance cases pass, as do samples for all 55 Lorentz
generators. The wrong primal/dual assignments are not silently fitted to the
defect.

In the exact 37-coordinate P04 map space, the gauge-admissible candidate plus
gauge span has rank 14. Adding the frozen defect raises it to 15. In the
20-coordinate gauge quotient, the candidate rank is 4 and the frozen class
raises it to 5. The primitive separator is
\(\lambda=(1,1,0,\ldots,0)\): it annihilates every candidate composition
and gives \(\lambda(R_{\rm frozen})=-405/16\). Hence no correction in this
specified class cancels the frozen P04 defect. For \(A^{\oplus m}\), any
\(YX\) is a sum of same-irrep single-copy products, so arbitrary finite copy
count does not enlarge the candidate linear span.

This does **not** exclude mixed auxiliary irreps, different engineering
degrees, modifications of the old-old laws or gauge presentation, nonlinear
corrections, or an off-shell 11D supergravity completion. The earlier strict
four-form parent question is a different construction.

## Exact receipts

- Composition: `scripts/offshell11/p04_aux330_composition_screen.py`, SHA-256
  `47d0c0ed57847dfd09a2ba50ca52f8bb556a5510d1322b921b5f8af39d0e698d`;
  `results/direct_splitting_p04_aux330_composition_20261031/receipt.json`, SHA-256
  `78bda459c813364acd867d3835d60e18ae514e9d680125e2f4633fe0132d6e90`.
- Full boost covariance: `scripts/offshell11/p04_aux330_variance_canary.py`,
  SHA-256 `3ff188328f64c5a23d6fd3875f1f992dfa211d52e1cf451a5aec988f148bebaf`;
  `results/direct_splitting_p04_aux330_composition_20261031/variance_canary.json`,
  SHA-256 `81bcca699dfef011a0ce6fb0bfba842e363cd05a3f3180399290ae4cd8217005`.
- Independent Hom/variance audit:
  `results/direct_splitting_p04_aux330_composition_20261031/variance_hom_independent_audit.json`,
  SHA-256 `f12d321140ee6a59f82128d13df63cea3d0186d6e86255560742e969a7079668`.
- Independent span audit:
  `results/direct_splitting_p04_aux330_composition_20261031/independent_audit.json`,
  SHA-256 `2c3c067ae0aa81d5325045c8574178787845cfcd6c3c5b3239a6d7889944fb47`.
- Complete candidate-irrep inventory:
  `results/direct_splitting_p04_auxiliary_x0_inventory_20261031.json`,
  SHA-256 `9356e7a78a3632bf3f4cf7f42dc23d2368a4826c8588a857368b10cef92317dc`.
