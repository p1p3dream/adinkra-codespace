# Exact source-gauge descent obstruction for the 77-column family

**Superseded for the covariant family.** The ranks below concern literal archived inputs. The [covariant B5 repair](physical-fk-b5-10001-repair-and-scalar-candidate-20261119.md) replaces columns 15 through 22 and finds scalar-preserving rank 76 at three primes, not 77. A six-column candidate survives the projected refinement and factors exactly through the source scalar at the actual highest X5 row. The all-six condition still has rank 77.

19 November 2026. The final group closed the \(p^2D^{12}\) source-family calculation. The result uses the actual post-projector \(\rho_5X_5\) readout, the primal translation table, and all 77 frozen columns. No quartic or dressed-vector rank increment is needed.

## Main result

The **freely parameterized five-form gauge \(G_5\) alone** excludes every nonzero linear combination of the 77 columns from descending through any target gauge image annihilated by the matched \(X_5\) curvature. This is already a scalar-preserving source gauge: the independent literal computation gives \(D^\alpha(G_5)_\alpha=0\) identically. Consequently the result also excludes the full declared scalar-preserving gauge choice. It does not assume the scalar-changing \(G_3\) or \(G_4\) gauges and does not assume any vector-source gauge. One Cartesian five-form sample already gives the nonzero minor.

The unrestricted vector channel \(G_1\) also independently excludes the 77 columns, for formulations that allow that free vector law. The restricted transverse-vector sample is not interchangeable with it.

| Source test | Leading rank | Cubic rank on tested leading kernel | Certified joint rank |
|---|---:|---:|---:|
| Free \(G_1\) | 40 | 37 | **77** |
| Free \(G_2\) | 60 | 15 | 75 |
| Free \(G_5\) | 67 | 10 | **77** |
| Free \(G_2,G_5\) | 67 | 10 | **77** |
| Transverse vector on \(p_0=p_1=0\) only | 35 | 35 | at least 70 |

The numbers agree at all three primes. For the full-rank rows characteristic-zero rank 77 follows from any admissible field. The lower-rank modular rows are not claims of characteristic-zero survivors.

## Raw-byte verification

Group 30 finished all 752 words, processing 12,620,917,453 raw terms in its three lanes. Its rows hash is `1018dfff161a1bdbb6b5d23fe7998ca100e6973ddfd3ec2f54f8e5200f57991a`. The [degree-resolved rank artifact](../results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/gauge-degree-resolved-rank-all-complete-20261119.json) identifies the physical rows and exact source support used in every case.

The [independent raw-minor verifier](../scripts/fk/verify_physical_x5_source_descent_minor.py) ignores the previously reduced matrices. It reconstructs the selected leading block \(L_P\), a complementary basis \(K\), and the cubic block \(C K\) from authenticated Gaussian row bytes. It checks \(L K=0\) on the selected leading rows and that the projection \(U\) of \(K\) onto the complement of the pivot columns is invertible. In the permuted original column order the whole determinant is
\[
\det(L_P)\det(C K)/\det(U).
\]
In the \(G_5\)-only case these three full determinants are 344,419,306, 669,103,395, and 73,421,669 at the pinned primes in ascending order. The [local witness](../results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/independent-raw-source-descent-minors-20261119.json) and the [Stonkbot replay](../results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/source-descent-remote/descent-independent.json) agree on every selected matrix coefficient and determinant. Cubic columns 19 and 20 are absent from this archive but have zero coefficients throughout the displayed complementary bases. The determinant holds for every completion of those unused entries. They were not treated as zero responses.

The [GPU queue receipt](../results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/source-descent-remote/support.json) records a terminal `rank-77-no-refinement` result. The seven-band refinement was deliberately skipped, not abandoned in progress. There is no coefficient survivor in this conditional family to pass to the physical equation test.

## Boundary for the physical F/K program

This closes a sharper branch than the earlier all-six calculation: scalar preservation no longer supplies an escape **if the freely parameterized five-form law is treated as a gauge and its target image must preserve \(X_5\)**. No choice of the independent metric scale term changes this hook test. This remains a bounded ansatz and a specified gauge class. It neither selects the physical source gauge law by itself nor derives \(X_5\) from the ordinary Riemann, four-form and Rarita curvatures. That last implication actually fails on the unrestricted matched source, so it cannot be inserted silently.

The open physical step is to construct or exclude descent under the ordinary curvature complex directly, with both independent matter gauge images and with the ordinary Euler quotient. A literal Eq. (25) ordinary Weyl row avoids adding the hook as an assumption. The source, gauge and momentum transports for that test must be certified independently before converting a computed rank into a physical exclusion.

## Literal ordinary Weyl readout

The next route now has a native [literal Eq. (25) export](../results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/ordinary-weyl-eq25-cartesian-route-20261119.json). Take \(x=e_0+e_1\), \(y=e_2+i e_3\). This is a totally isotropic two-plane in the complexified Lorentz metric. In the ordinary Riemann convention the selected component is
\[
R(x,y,x,y)=p(x)^2h(y,y)-2p(x)p(y)h(x,y)+p(y)^2h(x,x).
\]
It sees only the Weyl part, since every metric contraction on the selected two-plane vanishes. It kills a pure vector gradient identically, is independent of the Eq. (25) scale, and kills every antisymmetric Lorentz compensator. The actual metric is obtained by symmetrizing the literal inverse frame with its Lorentz signs. A direct Cartesian DH unit gives \(1/8\) in the timelike test, so the readout is not a zero canary.

The matched-lower spinor pullback keeps 16, 32, and 16 terms in the three slots. Both the ordinary and reciprocal target charts are exported, with **30,720** exact Gram-join checks between them; their coefficients are not interchangeable. The remaining calculation is to bind the correct reciprocal PBW descent and the momentum variables of the 77-column source to these ordinary metric rows. No rank in the ordinary curvature complex is inferred from this route export.
