# Conditional real-structure transport through the formal adapter

Date: 2026-10-28. Status: an internally consistent **candidate** star structure for the linearized arrows, gauge incidences and translation. It is not a source-imposed Majorana or full action equivalence certificate.

Start with the chosen ordinary odd-Grassmann star in `grassmann-reality-branch.md`: source `h`, `psi`, and physical odd `epsilon` are real, while source `A3` is imaginary. Their gauge parameters inherit the same parity as their fields. Use the exact complex scalar adapters in `fourier-sign-branches-v1.json` and interpret formal `p=partial/s` as an operator, so `p*=-p` for either `s=+i` or `s=-i`. At fixed Fourier momentum this shorthand must instead be implemented by the opposite-mode pairing.

`real-structure-transport-v2.json` checks both Fourier signs and both interaction signs against the corrected distinct-spinor star rule. The transported internal parities are:

| Formal derivative phase | Internal `h,A3` | Internal `psi` | Internal odd `epsilon` | Internal `p` | Internal `xi,Lambda2` | Internal local SUSY gauge parameter |
| --- | --- | --- | --- | --- | --- | --- |
| `partial=+i p` | real | real | imaginary | imaginary | imaginary | imaginary |
| `partial=-i p` | real | imaginary | real | imaginary | imaginary | real |

For either branch, the real symmetric frozen BF bilinears have the required bosonic parity, the FB terms with one `p` have the required gravitino parity, all three gauge gradients have their target-field parity, and the two-parameter translation term is real. The `+i` branch's imaginary internal parameter is therefore not a contradiction: its odd product with a real internal gravitino is real under the chosen anti-automorphism. The earlier real-spinor commutant boundary only excluded a **direct coordinate-real-to-coordinate-real** parameter identification.

This is a parity-level consistency check, not a termwise star-conjugation replay of all array coefficients. The ordinary Grassmann anti-automorphism and source field parities have not been pinned as the paper's physical convention. It does not bind the BRST ghost/antifield star, opposite Fourier modes, the interacting action, Euler homotopy, or a real off-shell representation. Neither formal Fourier sign is selected by this check.

The earlier v1 transport receipt used only the rank-one/rank-two bilinear parities, which were unchanged by the corrected star rule, but it referenced the superseded parity v1 receipt. V2 replaces it as the current dependency-checked result.
