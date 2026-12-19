# Systematic theta-nine widths and one seven-row Clifford family

The allowed (C_{10}) multiplicity space has dimension **2567** at compact-scalar weight (+2). The exact (q_0) kernel has dimension **800**, leaving **1767** image directions before the seven-row projection. The supplied functional (H) annihilates the four archived columns and all **180** literal maps in the tested ((3,2)) and ((2,1)) Clifford family. It evaluates to **(18538/64491)** on the source. This proves nonmembership in the enlarged tested span only.

## Multiplicity and kernel count

Take (Gamma_3otimes Lambda^{10} Sotimes S^*) before taking a weight slice. Use the exact low-degree cone characters
[
 Gamma_0=1,quad Gamma_1=S,quad
 Gamma_2=operatorname{Sym}^2S-V,quad
 Gamma_3=operatorname{Sym}^3 S-Votimes S .
]
The third-degree subtraction is exact because the first quadric syzygies are internal degree four. Compute the Weyl alternating sum on the integer weight characters of (Gamma_jotimesLambda^{13-j}Sotimes S^*), (0le jle3). Each of the four allowed shapes contributes one compact-scalar (+2) line per copy. The bound minimal-resolution table has no internal degree 13: the rows on either side have internal degrees 12 and 14. Thus the four-term Koszul tail is exact through this domain. For each shape its (q_0) kernel multiplicity is (m_2-m_1+m_0), not a projected image rank.

| Shape | (m_0) | (m_1) | (m_2) | Domain (m_3) | (q_0) kernel | (q_0) image |
|---|---:|---:|---:|---:|---:|---:|
| ((1)) | 1 | 7 | 29 | 76 | 23 | 53 |
| ((2,1)) | 5 | 55 | 253 | 667 | 203 | 464 |
| ((3)) | 2 | 24 | 112 | 277 | 90 | 187 |
| ((3,2)) | 14 | 139 | 609 | 1547 | 484 | 1063 |
| Total | | | | **2567** | **800** | **1767** |

## Genuine, type-separated packet

Use the compact-invariant longitudinal-plane Weyl polarization (R) with normalized sectional entries ((-36,4,-4,1)) as in the earlier curvature construction. Form (A=(2k)otimes R) in (Votimes W_{22}) with all five indices up. The cross Casimir (X=-sum_{i<j}eta_ieta_j L_{ij}^{(0)}sum_{s=1}^4L_{ij}^{(s)}) has eigenvalues (2,-10) on the compact (+2) ((3,2)) and ((2,1)) summands respectively: the corresponding full eigenvalues are (54,30), and (C_V+C_{22}=10+40). Adding or removing a single vector box in (Votimes W_{22}) leaves only those two at compact (+2); the three-row summand has no compact scalar. Use (P_{32}=(X+10)A) and (P_{21}=(2-X)A), without dividing by 12. Their eigenvalue identities, boost weight and invariance under all 36 compact planes pass on the full literal tensor. Both packets have 1736 nonzero ordered entries.

For each packet the bounded test assigns any two ordered external slots to (lambda^TCGamma_{[ij]}lambda). In the (K^4) family split the remaining three slots arbitrarily between (v^TCGamma	heta) and (lambda^TCGamma	heta), keeping the order within blocks. In the (K^3) family assign all three remaining slots to the skew (	heta^TCGamma_{[ijk]}	heta/2) and use rank zero in the other two factors. There are 80 and 10 maps per packet. Each map is defined by full Clifford and invariant contractions on the actual cone before evaluation. Its ID records the pure ambient type, the (K) power and its ordered slot assignment. These are literal intertwiners, not claimed independent copies or a spanning Hom basis.

The checker evaluates (q_0) on each exterior product with the literal wedge signs, but reads only the four coordinates needed for (H) unless a new (H)-direction is found. A vanishing (H) is not a zero seven-row column. The 90 maps of type ((3,2)) and the 90 of type ((2,1)) all have zero (H); the former have 60 and the latter 72 nonzero evaluated exterior numerators before the functional. The archived source has nonzero (H), so there cannot be one common combination of these maps and the four archived ones on all seven rows, without having to compute their enlarged seven-row rank. Only the archived four-column rank (4) and augmented rank (5) are included as rank data.

## Coverage

The first batch completes the slot assignment family specified above. It does not enumerate the 1063-dimensional ((3,2)) or 464-dimensional ((2,1)) Koszul images. It provides no new copy-basis coverage in the 53-dimensional vector or 187-dimensional symmetric cubic images. More generally, the number of these 180 maps that are independent modulo the (q_0) kernel is unknown; it cannot be subtracted from the character budget. Counting only the four already independent charts leaves at most 1763 complementary image dimensions for the joint domain, not a count of missing copies type by type. No additional source word, holdout or earlier top row was computed. The bounded check took 2.71 seconds with peak RSS 168,755,200 bytes.

[Receipt](p05_full32_metric_c10_seven_row_image-20261203.json) · [Checker](../../../scripts/offshell11/p05_full32_metric_c10_seven_row_image.py).
