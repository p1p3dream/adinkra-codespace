# Complete conditional tensor-pattern join for frozen supercharge arrows

Date: 2026-10-28. Status: exact frozen-array coefficient coverage against direct published tensor formulas after a **formal same-gamma-word identification**. The paper has the opposite metric signature; the complex conversion is in `source-signature-adapter.md`. This is not yet a real physical source-to-array adapter or P00 acceptance.

## Exact coverage

Two read-only verifiers rehash `QGAUGEP1` and the Majorana/Clifford basis `H1760MJ1`, build signed-permutation gamma actions, and check every coefficient of the four frozen supercharge blocks. Their source formulas are the direct component transformations in [Part IV, arXiv:0901.4860](https://arxiv.org/abs/0901.4860), Eqs. (236)-(238), PDF pp. 39-40, with the flat field strength defined in [Part I, arXiv:0901.3651](https://arxiv.org/abs/0901.3651), Eq. (130), PDF p. 22.

| Frozen block | Checked integer coefficients | Nonzero cells | Direct-source factor under formal same-gamma-word identification |
| --- | ---: | ---: | --- |
| Metric BF | 743,424 | 3,872 | `i/8` times stored BF metric |
| Three-form BF | 1,858,560 | 15,840 | `ktilde` times stored BF three-form |
| Metric `six_FB` | 8,177,664 | 38,720 | stored metric `six_FB/12`, equivalently `FB/2` |
| Three-form `six_FB` | 20,444,160 | 464,640 | `-i ktilde six_FB/3`, equivalently `-2i ktilde FB` |
| **Total** | **31,223,808** | **523,072** | Structural comparison, not physical normalization. |

`source-bf-metric-fb-v1.json` and `source-threeform-fb-v1.json` are deterministic receipts. The BF and metric-FB verifier detects diagonal-halving, three-form sign, and metric-FB sign mutations. The three-form-FB verifier checks all 121 ordered Clifford anticommutators, all zero cells, and a forced five-gamma sign mutation. The five-gamma/three-gamma contraction that makes the latter ratio hold is derived in `source-threeform-fb-join.md`. Neither verifier calls a historical producer or replays closure.

## Primary-source conventions that changed the interpretation

Part I, §2, PDF p. 4, explicitly states **unweighted** index brackets and signature `sigma=(+,-,...,-)`. The frozen gamma payload uses `eta=(-,+,...,+)`. Part IV Eqs. (6) and (8), PDF p. 2, independently exhibit the factors 2 and 3 expected from those unweighted gauge brackets. Part IV Eq. (235), PDF p. 38, gives `hat F=bar F+lambda ktilde` times a gravitino bilinear, so the boson-only linearized `hat F` equals `bar F`; Part I Eq. (130) gives its flat exterior derivative. The direct Part IV law avoids extracting the physical gravitino variation from the purely imaginary antifield of the shorter [arXiv:0903.0259v1](https://arxiv.org/abs/0903.0259).

The earlier `linearized-bf-ratio.md` and `linearized-metric-pair-constraints.md` assumed unit-weight brackets and identical metric signatures. They are explicitly superseded as physical candidates. The array checks above are still valid as **tensor-pattern checks**, but their printed factors must be transformed by a complex Clifford phase before comparing source and stored fields. `source-signature-adapter.md` does that symbolically and finds all four scalar equations consistent on the paper's interacting branch. Part II now fixes the printed Dirac bar and charge-conjugation matrix, and a chosen complex gamma realization passes those source constraints. The Fourier convention and complete real Majorana/Grassmann map remain open.

## Remaining P00 gate

A full **real** source-equivalence certificate still needs a single invertible field, gauge-parameter and supersymmetry-parameter map preserving the intended Majorana/Grassmann structures, Fourier phase, translation/gauge algebra and Euler/action sector. A different numerical paper gamma basis would require an explicit similarity, but the chosen `i Gamma_I` realization already satisfies all printed Part II matrix properties. The exact full-array structural checks do not establish off-shell closure, an invariant action, a parent realization or irreducibility.
