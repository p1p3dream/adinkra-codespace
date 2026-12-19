# The literal gamma-traceless radical partner is exact

**Result.** At nonzero null momentum, the literal gamma-traceless \(128\) projection of \(R\omega\) is a boundary at ghost three and radical count five. This contrasts with the [nonboundary gamma-trace \(16\)](p05_full32_cartan_omega_radical_trace-20261203.md). For the selected length-two torsion generator, the leading radical action therefore requires a trace spinor partner; this particular map does not require a \(128\) partner.

## Exact primitive, not a modular zero

Use the same actual \(\omega=Du\), the same radical charge conventions and the same projection of \(V^*\otimes U\) as in the trace calculation. The literal \(128\) projection is a closed cochain with 26,995 evaluated entries. Reconstruct a rational primitive in the joint \(V^*\otimes U\) evaluation basis, then project the primitive to \(128\). The projection commutes with the null differential, which is neutral on the spectator tensor.

The [compressed witness](p05_full32_cartan_omega_radical_traceless_primitive-20261203.json.xz) records the normalized joint primitive. Its scale is \(506920960/9\); after this scaling and projection, the primitive has 239,441 nonzero evaluated entries. The [checker](../../../scripts/offshell11/p05_full32_cartan_omega_radical_traceless.py) verifies the prescribed weight and parity of each row, the exact stabilizer equations, and the complete rational identity \(d_2 q=(R\omega)_{128}\) at the dense Cartan orbit point. The rational reconstruction used prime fields to find the primitive, but the conclusion does not come from a vanishing residue or from a rank plateau.

The independent character dimensions of the joint ghost-two input bidegrees are \((153,209,71)\). The necessary stabilizer rows have exactly those nullities modulo a good prime. By the dense orbit injection and equality with the characteristic-zero dimensions, the exact stabilizer solutions are the values of genuine global cochains. Thus the evaluated boundary identity holds on the whole Cartan cone in the tested compact channel, not only on a slice of lambda.

This closes the leading two-projection partner test for **this** torsion generator. It does not show that all \(128\) cohomology is zero, that a vector-plus-trace roster is sufficient for all charges, or that other choices of attachment have the same partner requirements. It does not alter the fixed-trait ordinary field readout or establish a Lorentz-covariant or off-shell completion.

[Exact receipt](p05_full32_cartan_omega_radical_traceless-20261203.json).
