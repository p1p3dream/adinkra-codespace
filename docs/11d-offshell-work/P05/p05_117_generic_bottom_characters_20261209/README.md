# Comparison of the three bottom representation tests

The standalone specific 117 copy has a 30-dimensional generic four-form search space. The alternative bottom inputs do not lower cost by generic dimension: the 1144-dimensional input gives 40, and the 1408-dimensional input gives 80. These numbers count possible generic intertwiners, not regular lifts or physical waves.

Restricting the rotation representation to the generic little group gives 210+120 for the 330, 770+320+54 for the 1144, and the two 560s plus the two 144s for the 1408. The respective multiplicities on one geometric factor are (8,7), (8,9,3), and (13,12,8,7); adding the conjugate factor gives the totals above. The computation applies the signed Weyl alternant to all Clifford exterior degrees and checks both polarizations; the arithmetic is integral. See [source](count.rs) and [output](results.txt).

The [edge check](edge.rs) and [output](edge.txt) concern possible rotation tensor channels, not the actual charge arrows. The latter require nilpotence on the residue fibre and the genuine punctured charge action; see the [filtration proof](../p05_117_wave_vertex_charge_filtration_20261209.md).
