# Checked algebra behind the matched-pair and wave-tail statements

Run `lean Matched.lean` with Lean 4.19.0. No external packages, unchecked declarations or placeholders are used.

The checked statements are the zero/full alternatives for saturated matched submodules and the classification of closed three-tower index thresholds, including the bottom four-form implication. The generic simplicity, localization/denominator hypotheses, actual charge arrows and their geometric identifications are mathematical inputs. This file does not check the physical matrix entries, prove those inputs, or decide the matched cokernel at zero.

[Geometric argument](../p05_117_matched_saturated_irreducibility_20261209.md) · [charge arrows](../p05_117_wave_vertex_charge_filtration_20261209.md)

`lean ChargeFiltration.lean` checks the second finite argument independently of any choice of matrices. In a parity-odd, multiplicity-one three-summand graph with no length-33 path, the two established forward arrows forbid both reverse arrows. The reachable summands in one, two and three steps are exactly the two lower layers, then the socle, then none. The premises linking this graph to the actual charge action are in the [filtration proof](../p05_117_wave_vertex_charge_filtration_20261209.md).
