# Source bridge audit: 11|32 holonomy versus 4|4+7 physical fields

Date: 2026-10-31. Scope: three inspected primary sources, not a literature-wide absence claim.

## Decision

None of the three inspected sources prints a full 11|32 polynomial map from the Gates-Nishino gamma-traceless \(\widehat H_\alpha{}^a\) and independent scale superfield to the physical three-form \(C_3\) **and** gravitino in one convention. They provide complementary, differently typed constructions. The equality of the 165-dimensional holonomy and three-form Lorentz representations is not a field identification.

| Source | What it explicitly constructs | Bridge status |
| --- | --- | --- |
| [Gates and Nishino, hep-th/0101037v4](https://arxiv.org/abs/hep-th/0101037) | A full 11|32 linearized superframe. Table 1 identifies \(\Psi_{[3]}\) as a holonomy form acting on the **spinorial frame**, not as a super-three-form. Eqs. (39)-(40) solve it algebraically from \(D\widehat H\) by conventional constraints. Eq. (25) gives a spinorial-frame vector-spinor, with an independent scale-superfield term. | No equation identifies \(\Psi_{[3]}|\) or its curl with physical \(C_3\) or \(G_4\); Eq. (25) is not by itself a normalized physical gravitino extraction. |
| [Becker, Butter, Linch and Sengupta, arXiv:2101.11671v3](https://arxiv.org/abs/2101.11671) | A 4D \(N=1\), \(4+7\) component embedding of the physical 11D fields and four manifest off-shell supercharges. Eq. (1.1) fixes the on-shell physical component supersymmetry normalization; Eqs. (1.4)-(1.6) give its off-shell modifications. Eqs. (2.2a-d) and (2.6a-d) extract \(C_3\) and the gravitino from the 4D \(N=1\) prepotential collection. | Its input is not \((\widehat H_{320},\Psi_{\rm scale})\); it does not supply a map from those 11|32 variables to its prepotentials. |
| [Becker, Butter and Sengupta, JHEP 11 (2022) 127](https://par.nsf.gov/servlets/purl/10650496), [arXiv:2207.14327](https://arxiv.org/abs/2207.14327) | An explicit *supergeometric* 4|4+7 construction from 4D \(N=1\) prepotentials. Eq. (3.101a-d) gives the four bosonic-index sectors of \(C_3\) up to exact pieces. Eqs. (3.53), (3.64), (3.65) give gravitino-frame components, with covariant field-redefinition coefficients fixed later by connection choices. | It restricts the odd coordinates and form legs to 4|4+7, not a full 11|32 extraction from Gates-Nishino \(\widehat H\). |

## Why the 2022 construction is not the missing full-superspace map

The 2022 paper splits the 32 odd coordinates in Eq. (3.32) and sets \(\theta_{m\alpha}=\bar\theta_{m\dot\alpha}=0\), with their differentials zero, in Eqs. (3.33)-(3.34). Its Eq. (3.36) retains 11+32 *frame labels*, but the text immediately says that every form leg runs only over 4|4+7 and that this collection is rectangular, not a traditional full superspace vielbein. Section 4.1, Eqs. (4.1)-(4.4), says derivatives in the other 28 odd directions do not enter the restricted Bianchi identities. Thus the 32 labels on the retained frame cannot be read as 32 available odd source directions. This is a category change, not a normalization choice.

There is also a source-object change. The 2022 three-form is an actual superform: Eq. (3.7) introduces \(\widehat C_3\), Eq. (3.8) its curvature, and Eq. (3.101) its restricted prepotential solution. Gates-Nishino explicitly calls its holonomy \(p\)-forms "form (but not super-form) superfields" in the discussion preceding its frame expansion. Its \(\Psi_{[3]}\) acts in the Clifford-valued spinorial frame. Applying an exterior derivative to that coefficient is a candidate construction, not a source-given physical identity.

The nearest explicit 2022 formulas are Eq. (3.101a-d): \(C_{mnp}\) comes from \(\Phi_{mnp}+\bar\Phi_{mnp}\) and a \(G_2\)-dual contribution from \(\widehat H_m\); \(C_{a mn}\) comes from \([D_\alpha,\bar D_{\dot\alpha}]V_{mn}\), derivatives of \(V^p\), and \(X^p_{\alpha\dot\alpha}\); \(C_{abm}\) comes from spinor derivatives of \(\Sigma_{\alpha m}+\Psi_{m\alpha}\); and \(C_{abc}\) comes from \(X\), \(H_{\alpha\dot\alpha}\), and their 4D spinor derivatives. These formulas fix a usable **restricted 4|4+7** map, modulo exact three-form gauge pieces. Eq. (3.53) gives the external leg of an extra gravitino from \(\Psi_{m\alpha},\widehat H_m,X_{m\alpha\dot\alpha},W_{\alpha m},\lambda_{m\alpha}\), while Eqs. (3.64)-(3.65) give further extra-gravitino components. The \(\widehat H_m\) here is a seven-component 4D \(N=1\) partial invariant, defined in Eq. (2.10f), **not** the 320-component Gates-Nishino \(\widehat H_\alpha{}^a\).

## Exact missing input for a coefficient comparison

An implementable comparison needs a typed, gauge-compatible pullback

\[
T:\ (\widehat H_{320},\Psi_{\rm scale})/K_{11|32}
\longrightarrow
(H_{\alpha\dot\alpha},\Psi_{m\alpha},\Phi_{mnp},V_{mn},\Sigma_{\alpha m},X,V^m,\ldots)/K_{4|4+7},
\]

together with the 11|32-to-4|4+7 odd restriction, fixed \(G_2\) spinor and frame, component/Wess-Zumino section, reality and Fourier conventions, and a proof that the source gauge generators descend through \(T\). Only then can Eq. (3.101) and the gravitino-frame formulas be composed with \(T\) and compared to Gates-Nishino Eqs. (25), (40), including the scale and Lorentz terms. The available papers do not print \(T\). No exact coefficient test of a full physical \(F/K\) bridge is therefore source-typed yet.

This does not establish that no such \(T\) exists, nor that a full 11|32 physical extraction is impossible. It bounds what these three sources actually supply.

## Reproducibility

The inspected NSF 2022 PDF was downloaded locally as `/tmp/JHEP11-2022-127.pdf`, SHA-256 `d68da3e4b6fc49b9b8048091ee32d21244df62cd8203ebbae39a4ece3f980109`. The inspected Gates-Nishino official TeX gzip has SHA-256 `9405ca44a0036567cf86bfbc89de097d8b064612c314b28f31d614e4553a4453`. The local 2021 PDF at `docs/11d-offshell-work/P05/source/2101.11671v3.pdf` has SHA-256 `e910579e39907a281f07cd285524fc8b0bf1d60a4eaef1251fc8ac1c1644014d`.
