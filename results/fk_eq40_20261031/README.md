# Conditional Eq. (40) three-form canary on nonzero H-hat

Date: 2026-10-31. This is an exact F/K source-convention probe, **not** a physical identification of the semi-prepotential with the 11D three-form.

## Source and the missing bridge

The primary source is [Gates and Nishino, *Deliberations on 11D Superspace for the M-Theory Effective Action*, hep-th/0101037v4](https://arxiv.org/abs/hep-th/0101037). The official PDF SHA-256 is `3d40a1b32fa4491dee56b3e99802172d2c5039b2de198b987ce121a1bbb15cc3`; its official TeX gzip SHA-256 is `9405ca44a0036567cf86bfbc89de097d8b064612c314b28f31d614e4553a4453`. The source's Eqs. (39)-(40) fix the conventional `Psi_[3]` holonomy projection from `D H`, including its coefficient. They do **not** identify that holonomy with the physical component potential `A_3` or fix its normalization relative to graviton and gravitino sectors. No such source binding was inferred from matching tensor types.

The independent component convention `G_4=dA_3` is standard and is also used in [Becker et al., arXiv:2101.11671](https://arxiv.org/abs/2101.11671). It does not bridge that paper's component `A_3` to the Gates-Nishino `Psi_[3]` holonomy. The present canary therefore tests the **conditional** assignment `A_3 := Psi_[3]` and its exterior derivative. The receipt explicitly retains `physical_A3_identified=false`.

## Exact canary

`scripts/fk/eq40_nonzero_h_canary.py` reads the pinned real Majorana and charge payload, SHA-256 `9e93baf58e60ccd9b4e2be2eab2ca722a03c770dfabacb6619056ae901ce2044`, checks its Clifford relations, and constructs the repository's first canonical nonzero gamma-traceless 320-state input. Its nonzero components are `H_0^0=H_1^0=1`, with `D_16 H` as the first jet and formal momentum `p=e0`. The gamma trace vanishes; reversing the time-component sign makes one trace cell nonzero.

The source-normalized projection gives `Psi_123=+1/48`. The conditional curvature has `G_0123=+1/48`, four nonzero four-form coordinates in total, and zero residual in all 462 five-form Bianchi cells. Doubling the Eq. (40) coefficient changes the witness to `+1/24`. A separate two-momentum gauge control uses `p=e0+e2` and `Lambda_13=1`: `d(p wedge Lambda)=0`, while reversing the middle sign of the gauge map gives the exact nonzero witness `2` in the `0123` curvature cell.

The receipt `receipt.json` has SHA-256 `58175ec9f190a8581780f248462128993037097de83813830c862f745f0f3876`. It reproduced byte-identically on the local workstation and stonkbot. This is tiny integer/rational arithmetic and did not use the GPU.

## Decision

The **conditional algebraic canary passes**. The attempted physical source binding **does not close** because the source does not say `Psi_[3]=A_3`, and neither this canary nor the existing closed candidate establishes that claim. This is an authority/convention gap, not a signed mismatch in the tested Eq. (40) projection. Separately, the existing raw `W` branch fails the physical four-form Bianchi identity and is neither equal nor proportional to the closed candidate on the pinned nonzero-H column. That is a structural reason not to relabel raw `W` as `G_4` by a scalar normalization.

The next decisive input is an explicit component extraction or author-bound identification of `A_3` from the semi-prepotential, including relative scale. Only then does a full coefficient comparison and target-side kernel calculation have a physical interpretation. The 935-by-935 source-target join is a selector-origin normalization and does not supply this bridge or `K`.

## Later bounded screens

- `first-jet-threeform-hom-theorem.md` proves that Eq. (40) spans the one-dimensional momentum-degree-zero, H-only, one-spinor-derivative three-form space.
- `p2-descent-obstruction.md` excludes identifying the raw Eq. (25) spinorial frame as the physical gravitino without removing its derivative-Lorentz gauge orbit.
- `compensated-extraction-decision.md` removes that explicit p=2 contribution, but an independent scalar jet still obstructs the joint `A_3=cP40` trial identity.
- `scalar-second-jet-candidate-screen.md` tests the unique scalar two-derivative three-form addition. Its corrected exact calculation finds a support mismatch against the p=2-compensated Eq. (25) frame. An earlier zero-curl version of that screen was rejected after a graded-index audit; use only its corrected receipt.
- `primary-2022-source-bridge-audit.md` compares the full 11|32 spinorial-frame equations with the explicit 4|4+7 physical superform/prepotential formulas, and specifies the missing typed pullback rather than equating similarly shaped fields.

None of these conditional screens supplies the missing physical component extraction, complete `F/K` maps, or an irreducibility theorem.

## 19 November source-domain gate

The frozen 77-column physical-quotient specification writes its target input as the 320-coordinate gamma-traceless `H_hat`. The source-fixed v4 curvature stream instead has 321 inputs: those 320 coordinates **and an independent scale superfield**. Its direct Riemann sector has certified rank 321 on all 321 columns, so the scale column has a nonzero curvature response and cannot be dropped from that stream. The [source-domain audit](physical_f_source_domain_audit_20261119.json), SHA-256 `2fc40336fb943f03ac4f8273c6bc0a8ca4f5fd690e36e489f9a64d1b285cd70f`, binds the operator and rank certificates.

The focused source-level check `cargo test --bin adinkra-codespace source_fixed_scale_reaches_full_direct_riemann_path_with_two_momenta` passed on 19 November. It independently confirms a nonzero scalar-curvature trace for a scale-only input and exact Riemann Bianchi closure.

Consequently, completing the source-faithful physical `F` requires either retaining the scale input or proving an additional physical constraint or gauge identification that removes its response. This does not prove every possible `H_hat`-only operator impossible. The 321-column rank is over constant coefficients and does not settle polynomial syzygies or the physical target `K`. The three-form extraction remains the separate unresolved gate.
