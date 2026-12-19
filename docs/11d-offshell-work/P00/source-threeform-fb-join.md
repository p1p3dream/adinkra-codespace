# Conditional full three-form gravitino coefficient join

Date: 2026-10-28. This is an exact **structural** comparison of a pinned printed direct component law to one frozen array block under explicitly stated conventions. It is not a physical paper-to-payload normalization certificate. The source's opposite metric signature is handled separately in `source-signature-adapter.md`.

## Source and assumptions

The two direct physical gravitino flux terms in [Part IV, arXiv:0901.4860](https://arxiv.org/abs/0901.4860), Eq. (237), PDF p. 39, are

```text
-(i ktilde/72) Gamma_{v n r l s} epsilon F^{n r l s}
+(i ktilde/9)  Gamma^{n r l} epsilon F_{v n r l}.
```

Part I explicitly uses unweighted index brackets, so `F=partial_[a A_bcd]` is the usual four-term exterior derivative. For this check, take normalized antisymmetric gamma products, formally identify the source gamma words with the frozen Lorentzian `eta=(-,+,...,+)` words, and use the same spinor index ordering as `six_FB`. That formal identification is **not** the actual paper-to-array signature conversion: Part I uses `(+,-,...,-)`. No Fourier substitution, field/parameter scale, or complex Clifford phase is applied here. The explicit signature phase is analyzed in `source-signature-adapter.md`.

Let `U= six_FB` and `FB=U/6`. Fix an independent `A_abc` with `a<b<c`, momentum index `p`, output vector-spinor index `v`, and `quad=(p,a,b,c)`. If `p` belongs to `(a,b,c)`, the relevant `F` coefficient is zero and the stored block is zero. Otherwise:

- If `v` is outside `quad`, the printed five-gamma term divided by `i ktilde` is `-(eta_v/3) Gamma_(v p a b c)`. The stored `U` entry is `eta_v Gamma_v Gamma_p Gamma_a Gamma_b Gamma_c`, so the formal source coefficient is `-U/3`.
- If `v` is the position `r` in `quad`, the printed three-gamma term divided by `i ktilde` is `(2/3)(-1)^r Gamma_(quad without v)`. The stored ordered five-word contracts its repeated `v` to `(-1)^r Gamma_(quad without v)`; the explicit correction contributes `-3(-1)^r` more. Thus `U=-2(-1)^r Gamma_(quad without v)`, again giving formal source coefficient `-U/3`.

Consequently, under the formal same-gamma identification, the direct Eq. (237) three-form-to-gravitino coefficient divided by `i ktilde` equals `-2 FB` on every entry. This is a nontrivial gamma-reduction identity: comparing only the explicit `3` in the stored correction would miss the contraction of the ordered five-word. The actual complex signature conversion multiplies both gamma sectors by `-zeta`, as shown in `source-signature-adapter.md`.

`scripts/offshell11/verify_source_threeform_fb.py` rehashes the frozen `QGAUGEP1` and `H1760MJ1` payloads, checks all 121 ordered Clifford anticommutators, and compares the resulting signed-permutation source formula against **all 20,444,160 coefficients** of the stored three-form `six_FB` block. It verifies 464,640 nonzero cells, every other zero cell, and a forced five-gamma sign mutation. The deterministic receipt is `source-threeform-fb-v1.json`. This is full coverage of that one array block, not full supersymmetry closure or the other BF/FB blocks.

## Scalar-normalization gate remains open

The older same-signature, unit-weight notes derived incompatible naive scale equations; Part I now explicitly contradicts those assumptions. They are retained as a failed control, not a physical adapter. The corrected four-arrow complexified consistency equations are in `source-signature-adapter.md`.

Part II now fixes the paper's Dirac bar and distinct charge-conjugation matrix, and the chosen `i Gamma_I` realization satisfies its printed spinor-matrix identities. Next, bind the Fourier rule and complete real Majorana/Grassmann field structure, then test both metric and three-form blocks under one invertible real field/parameter map. Only then can P00 accept a physical source-normalization dictionary.
