# The \(m=3\) covariant slot is complete by a three-symbol Casimir complement

1 December 2026. This completes the symbol basis for the fixed raw \(N=8\), weight-13, \(m=3\) slot. The new symbols have not entered the product closure or the common-input pencil.

## Irrep channels and degeneracies

All weights below are in doubled orthogonal \(B_5\) coordinates. The cubic quotient is
\[
 P_3=V_{(3,3,1,1,1)}\oplus V_{(3,3,3,3,3)}
       =1408\oplus4224 .
\]
This is computed after subtracting the actual degree-three ideal \(V\otimes S\) from \(\operatorname{Sym}^3 S\). By reciprocity, compare the decomposition of \(H^3V\otimes P_3^\vee\) with that of \(\Lambda^7 S\). All contributing coupled-input multiplicities are one; the entire ten-channel result is:

| Cubic factor | Exterior irrep | Dimension | Exterior copies | Scaled quadratic Casimir | Graphs giving independent projections |
|---|---|---:|---:|---:|---|
| 1408 | \((3,3,1,1,1)\) | 1,408 | 1 | 135 | 1 |
| 1408 | \((5,3,1,1,1)\) | 10,240 | 1 | 187 | 1 |
| 1408 | \((5,3,3,1,1)\) | 28,512 | 2 | 215 | 1, 4 |
| 1408 | \((7,1,1,1,1)\) | 7,040 | 1 | 211 | 4 |
| 1408 | \((7,3,1,1,1)\) | 45,760 | 1 | 247 | 4 |
| 1408 | \((7,3,3,1,1)\) | 134,784 | 1 | 275 | 4 |
| 4224 | \((3,3,3,3,3)\) | 4,224 | 1 | 195 | 1 |
| 4224 | \((5,3,3,3,1)\) | 45,056 | 1 | 235 | 4 |
| 4224 | \((5,3,3,3,3)\) | 36,960 | 1 | 247 | 1 |
| 4224 | \((7,3,3,3,1)\) | 219,648 | 1 | 295 | 4 |

The low and high cubic factors contribute seven and four dimensions, respectively. Exterior eigenvalue 247 is a genuine collision of two contributing irreps; the cubic projector distinguishes them. The two copies at 215 are the **same** exterior irrep, so no central Casimir distinguishes those copies. Their actual two-column block has rank two. The projector uses the full set of distinct eigenvalues on \(\Lambda^7 S\), including values from noncontributing types, rather than a list of just the nine contributing eigenvalues.

## Coefficients in the quotient, not an ambient character assumption

The [highest-space receipt](scalar-superfield-pure-spinor-raw-n8-m3-channel-highests-20261201.json) assembles sparse matrices on ten genuinely coupled weight spaces. On the input \(H^3V\otimes P_3^\vee\), it imposes all positive simple roots, the momentum trace, and the eleven quadratic contractions dual to multiplication by the pure-spinor quadrics. The input vector therefore tests the actual cubic quotient, not a representative of an ideal direction. On the exterior side it imposes the same positive roots and chooses free coefficient positions in the highest kernel. The largest input and output weight widths are 1,133 and 2,277. Modular kernel dimensions match the characteristic-zero character counts at both 65,521 and 65,537. These unit-rank witnesses allow integral highest-coordinate lattices localized at either prime, without claiming a rational reconstruction of the full tensors. The quadric and momentum trace conventions pass 56,320 and 605 exact simple-root compatibility comparisons, respectively.

The [polarized evaluations](scalar-superfield-pure-spinor-raw-n8-m3-channel-evaluations-20261201.json) use the eight prior global graphs. They polarize the three momentum and three spinor slots, with denominator \((3!)^2\), and use the archived signed vector frame and the unchanged exterior-seven normalization. Sixteen exact calibration entries recover old pure-point coefficients. Probing the charts through the annihilators of the actual traces, and not just by ambient lambda monomials, proves the projection ranks in the table. In particular, neither cubic factor nor any contributing exterior type was missing outright. The old eight were linked across the blocks. Their projections now give a targeted way to separate these links.

## Three exact new symbols and the full minor

Let \(\Omega_\lambda,\Omega_D\) be four times the quadratic Casimirs on the two displayed factors, normalized so that \(w\) has eigenvalue \(w\cdot(w+2\rho)\) for doubled weights. Write
\[
 \Pi_\xi(\Omega)=\prod_{\eta\ne\xi}\frac{\Omega-\eta}{\xi-\eta}
\]
with \(\eta\) running over the distinct factor eigenvalues. This is a constant tensor-coefficient projector. On \(P_3\) it preserves the pure-spinor ideal because the latter is a \(\operatorname{Spin}(11)\) submodule. On \(\Lambda^7 S\) it preserves the exterior degree and does not change the momentum degree. No momentum inverse, choice of little-group gauge, or modification of the field charge is used. The exact new polynomial symbols are
\[
 \Pi_{135}(\Omega_\lambda)\Pi_{135}(\Omega_D)X_1,\qquad
 \Pi_{135}(\Omega_\lambda)\Pi_{215}(\Omega_D)X_1,\qquad
 \Pi_{135}(\Omega_\lambda)\Pi_{215}(\Omega_D)X_4 .
\]
The repeated 215 slot is filled by the two different projected graphs, not by claiming that a central projector splits its copies. All projector differences and the polarization normalizations are units at both audit primes.

The [assembled complement receipt](scalar-superfield-pure-spinor-raw-n8-m3-complement-20261201.json) places these three projected symbols after the original eight, in the same eleven highest-channel rows. The two 11-column determinants are \(34445\bmod65521\) and \(40248\bmod65537\). Since the complete character dimension is 11, this is a basis of the actual covariant slot. The proof does not discard the original graphs or reinterpret their proved exact directions. No result on raw left multiplication by a new symbol, a corrected output, a physical class, or the expanded common-input pencil follows from the basis alone.

The three [highest-space](../scripts/offshell11/build_quartic_pure_spinor_raw_n8_m3_channel_highests.py), [evaluation](../scripts/offshell11/probe_quartic_pure_spinor_raw_n8_m3_channel_map.py), and [complement](../scripts/offshell11/seal_quartic_pure_spinor_raw_n8_m3_complement.py) scripts reproduce the receipts. The CPU channel evaluation took about 49 seconds. No dense invariant expansion, new graph search, or GPU job was used.
