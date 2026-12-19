# The vector attachment needs a radical spinor partner

**Result.** For the selected literal torsion generator \(\omega=Du\), the gamma-trace \(16\) projection of \(R\omega\) is a **nonboundary** at ghost three and radical count five in the Cartan complex. This concerns this \(\omega\) and this attachment, not every possible attachment. The gamma-traceless \(128\) projection is a separate test.

## Actual projection and exact rank gap

Reconstruct the saved first-order primitive \(u\) and bind \(\omega\) to the evaluation digest in the [changed-complex receipt](p05_full32_cartan_changed_vector_complex-20261203.json). Apply each literal radical derivative in the dual exterior convention and use the invariant spinor metric to package all 16 inputs. Count drops from six to five. Highest vectors of doubled weights \((1,1,1,1)\) and \((3,1,1,1)\) in the spectator tensor \(V^*\otimes U\) generate spaces of dimensions 16 and 128, and their joint weight-by-weight coordinate change is invertible. The literal trace cycle has 4,465 nonzero evaluation coordinates and is closed.

At the dense Cartan orbit point, the trace-16 ghost-one and ghost-two stabilizer nullities agree with the independent global character counts: \((23,18)\) and \((41,59,21)\). In each bidegree the rank modulo 65521 of the integral stabilizer equations agrees with the characteristic-zero rank from density and the global counts. By a unit pivot the computed modular basis is the reduction of a local rational cochain basis. The recorded signed sums of evaluation coordinates give valid rank lower bounds in characteristic zero.

| Matrix | Size of selected minor | Determinant modulo 65521 |
|---|---:|---:|
| \(d_1\) | 37 | 26993 |
| \(d_2\) | 84 | 10208 |
| \([d_2\mid (R\omega)_{16}]\) | 85 | 4382 |

The \(d_1\) minor and \(d_2d_1=0\) give \(\operatorname{rank}_{\mathbb Q}d_2\le121-37=84\). The augmented minor gives rank at least 85 over \(\mathbb Q\). This is a characteristic-zero nonboundary proof, not a conclusion from modular inconsistency.

## Consequence for the attachment

The connecting map into ideal ghost-four cohomology is injective on this spinor component because the ordinary gravitational ghost-three cohomology is absent at count five. If \(g_0=d_A\widetilde\omega\), the connecting image of \(R\omega\) is \(-R[g_0]\), since the odd radical action anticommutes with the differential. The changed vector complex kills \([g_0]\) but not that spinor class. Therefore the two-generator vector attachment cannot by itself extend the old radical chain action, even at null momentum. If \(g_0=dE\) and the action extended, \(Rg_0=-d(RE)\) would be a boundary.

This test holds for the specified attachment and unchanged action on the old complex. A construction with suitable additional partners is not excluded. Nothing here settles a general Lorentz-covariant or off-shell completion.

[Replay checker](../../../scripts/offshell11/p05_full32_cartan_omega_radical_partners.py) with option --type 16, and [exact receipt](p05_full32_cartan_omega_radical_trace-20261203.json).
