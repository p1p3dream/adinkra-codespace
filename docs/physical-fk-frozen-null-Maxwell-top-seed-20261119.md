# Exact frozen Maxwell top-readout seed and its first cross-curvature failure

19 November 2026. A 30-term polynomial input in the unchanged gamma-traceless frame realizes the degree-two Maxwell generator in the top PBW coefficient. It has a nonzero lower metric band, so it is not a selected physical lift. The computation separates production of the top readout from the outstanding coupled equations.

## Exact source seed

Take \(C=e^0\wedge e^1\wedge e^2\wedge e^3\), \(E=p\wedge\) and \(I=\iota_{p^\sharp}\). The literal \(A_3\) plan and the 320 signed Cartesian typed frame directions were expanded at exterior degree 29. Only the uncontracted cubic \(D^3H\) symbol contributes to the top \(A_3\) word. The RTX 4090 confirmed rank **165 of 165** over \(\mathbb F_{257}\) on the selected elementary minor. The exact rational combination of its columns gives the top coefficient \(IC\) in \(A_3\), and hence \(EIC\) in \(G\). All source coefficients are linear in \(p\). The metric uses only one derivative and the Rarita potential uses an even number of derivatives on the frame, so neither has a degree-32 readout from exterior degree 29. These top identities do not divide by any component of \(p\).

The [seal](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-Maxwell-pure-top-seed-20261119/sealed.json) includes all 30 terms. The archived manifest contains the exact integer minor and the exact reconstruction is independently checked from its literal columns at seal time. The GPU rank is a characteristic-zero lower bound, not a substitute for the rational reconstruction.

## One null direction would have missed the defect

The metric band of exterior degree 30 is the uncontracted part of Eq. (25) followed by the ordinary double curl. It is zero at \(p=e^0+e^1\), but at \(p=e^0+e^2\) it has **210 nonzero coefficients**. For example, in PBW word mask 4,278,189,823, the coefficient of \(\mathsf R_{01,0\,10}\) is \(i/27392\). The [metric replay](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-Maxwell-pure-top-seed-20261119/metric-canary.json) records twenty exact null evaluations. In the degree-two Maxwell matter packet this metric band is at the wrong source weight; it must be canceled by a correction within the same matter packet, not by the separate metric packet. This rejects the chosen seed as a selected lift, not all preimages of its top curvature.

## The first complete covariant test has 18 input parameters

To retain \(G_{32}\) and both wrong metric bands \(\mathsf R_{32},\mathsf R_{30}\), the Maxwell matter packet only needs the four slots below. Lower exterior degrees cannot reach these rows, since the literal frame metric raises exterior degree by at most one, the frame three-form by at most three, and the scale metric and three-form by at most zero and two respectively.

| Slot | Exterior degree | Momentum degree | Multiplicity of \(\Lambda^4 V\) |
|---|---:|---:|---:|
| Frame | 31 | 0 | 1 |
| Frame | 29 | 1 | 16 |
| Scale | 32 | 0 | 0 |
| Scale | 30 | 1 | 1 |

The [character receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-Maxwell-pure-top-seed-20261119/covariant-top-packet-character.json) uses the doubled \(B_5\) spin weights, \(H=V\otimes S-S\), duality of spin exterior powers, and all 3,840 terms of the Weyl alternating sum. Thus this first necessary test has **18 equivariant parameters**, not one free unknown for every literal coordinate. The next computation must construct the actual 18 intertwiners and apply the literal rows. Passing these rows would not by itself verify the lower PBW equations.
