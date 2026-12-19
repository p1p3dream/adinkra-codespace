# Highest-target truncation does not descend through the gauge quotient

19 November 2026. This is a routing check on the corrected primal \(F_X=(X_2,X_5)\) and the matched projected vector gauge. It is not a new no-go theorem or a construction of the complete \(K\).

The current leading and cubic diagnostic workers retain the highest vector-spinor target state, with B5 label coordinates \((0,0)\) and basis ordinal 319. Their output templates apply \(F_X\) to that one embedded target state. This is different from taking one linear row after \(F_X\) acts on a complete target jet.

Let \(P_h\) denote projection onto the highest state by its actual reciprocal functional, followed by embedding into the 320. The exact target join and its inverse identify the same projection in Cartesian Majorana coordinates. On the vector gauge parameter \(\Xi^0\), take the degree-two exterior coefficient \(D_{17}D_0\). The full gamma-traceless gauge jet has zero \(F_X\) response. After truncation by \(P_h\), the corrected hooks give

| Readout | Ambient coordinate | Coefficient |
|---|---:|---:|
| \(X_2\) | 0 | \(-9/640\) |
| \(X_5\) | 54 | \(-i/384\) |

Thus \(F_XP_hK_\Xi\ne0\) while \(F_XK_\Xi=0\). A universal factorization of the diagnostic through physical hook rows is impossible. A rank computed on that diagnostic is not a physical quotient rank without a separate theorem restricting its domain to one on which the truncation is safe. The witness uses a full gauge jet, not an assertion that it is in the image of the 77 source candidates.

## Repair

For an actual hook row \(\rho\), use \(\lambda_{\rho,f}=\rho F_X(f,-)\) as a covector on the entire 320 for each outer derivative label \(f\). Compose these covectors with the fully transported target coefficients of \(A G\) and add every selected target state before taking the row restriction. This need not materialize all hook coordinates or a dense ambient operator: a fixed \(\rho\) requires only the target states in the support of its covectors. Exact representation transport and the matching momentum and exterior operation are required on each of those states. The finite-field GPU accumulation and rank tools can then run on actual composed rows.

The tests reproduce the two rational entries, verify that the complete test jet is gamma traceless, and reconstruct its 320-coordinate expansion before applying the two hook rows. For the two derivative labels alone, the rank-two and rank-five rows have 8 and 20 target states in their support. Summing the relevant terms gives zero exactly on the gauge trial, while the highest-state term alone does not. This test is run by `cargo test highest_target_truncation_does_not_preserve_vector_gauge_hook_descent -- --nocapture`. The current GPU diagnostic archives remain valid measurements of their own operators. No zero physical kernel or irreducibility follows from them.
