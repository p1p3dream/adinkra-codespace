# Which source gauges the exact 77-column rank actually excludes

**Superseded for the covariant family.** The ranks below concern literal archived inputs. The [covariant B5 repair](physical-fk-b5-10001-repair-and-scalar-candidate-20261119.md) replaces columns 15 through 22 and finds scalar-preserving rank 76 at three primes, not 77. A six-column candidate survives the projected refinement and factors exactly through the source scalar at the actual highest X5 row. The all-six condition still has rank 77.

19 November 2026. This uses the authenticated leading and complete available cubic shards of the actual post-hook highest \(X_5\) covector. It does not use the old highest-target truncation or the axis-retaining cubic sketch.

## Two different arrows

The six \(G_j\) in the 77-column calculation are the source substitutions
\[
 G_j:\Lambda^j V^*\longrightarrow\text{spinor prepotential variations},
 \qquad G_j(\Lambda)=\Gamma^{[j]}D\Lambda .
\]
The calculation tests \(\rho_5X_5 A_cG_j\) for the fixed \((p^2D^{12})\) coefficients \(c\). The \(G_j\) are not the target \(K\). In particular \(G_3\) is not the ordinary two-form parameter of the physical three-form potential.

The one-form channel has genuine vector type in the actual production convention. The native replay applies the source substitution to the stored free spinor slot, including the transpose in that contraction, removes the legacy phases and uses the pinned B5-Majorana join. In Cartesian coordinates the eleven parameter directions are \(i e_0,-e_1,\ldots,-e_{10}\). The same Clifford operators are recovered after transport to the matched lower-spinor convention. All 22,528 spinor matrix cells and all 121 parameter metric-pairing cells agree. The selected production seed in degree one is the timelike vector direction, with the stated scalar phase. It is an input to \(A_c\), not the target transformation \((P_{\rm dual}D\Xi,p\cdot\Xi/11)\).

## Exact rank by source channel

The raw verifier separates the original Gaussian sketch rows by their source degree and repeats elimination independently at all three pinned primes. It checks all the leading modular relations, computes a cubic restriction only on relation combinations supported by completed cubic shards, and verifies the resulting determinants directly. Unavailable cubic entries are not treated as zero.

| Source gauge parameter restriction | Leading modular rank | Certified joint rank lower bound | Characteristic-zero kernel upper bound |
|---|---:|---:|---:|
| \(G_0\) | 8 | 18 | 59 |
| \(G_1\), vector type | 40 | 64 | 13 |
| \(G_2\) | 60 | 68 | 9 |
| \(G_3\) alone | 73 | **77** | **0** |
| \(G_4\) alone | 73 | **77** | **0** |
| \(G_5\) | 67 | 75 | 2 |
| \(G_1,G_2\) together | 67 | 75 | 2 |
| All six | 73 | **77** | **0** |

For \(G_3\) and \(G_4\) separately, the archived cubic data already cover the entire support of the four-dimensional leading modular kernel. A nonzero joint minor at any of the primes is enough; in both cases it is nonzero at all three. This conclusion does not depend on assuming that all six candidate source transformations are genuine gauge symmetries.

For \(G_1\), the old archived cubic data gave only rank at least 57. Five completed resident GPU replays supplied groups 8, 9, 16, 17 and 32 and raised it to 64. Cubic coefficients of 30 source columns still touch its leading kernel and were not covered by these five additions. The [verified rank artifact](../results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/gauge-degree-resolved-rank-after-five-cubic-20261119.json) pins every original and added shard. The [Cartesian source-substitution check](../results/fk_eq40_20261031/post-hook-physical-x5-full-joint-77-20261119/source-gauge-one-form-cartesian-20261119.json) is separate from the rank computation.

## Conditional bridge to the matched geometric gauge kernel

The independently established [matched geometric kernel](physical-fk-full-null-hook-matter-obstruction-20261119.md) of \((\mathsf R,X_2,X_5)\) consists exactly of the target vector gauge arrows, including the correct scale leg. Hence any acceptable completion in this geometry of the form
\[
 \bigl(A_cG_j,S_j\bigr)=K_{\mathrm{vec}}T_j
\]
must satisfy the actual \(X_5\) row test. This is a necessary condition for a **gauge variation**, not an assumption that a physical field has zero \(X_5\). No freely chosen scale leg \(S_j\) can alter that row. Consequently, if the bounded prepotential construction is required to descend through either \(G_3\) or \(G_4\), no nonzero coefficient choice among these 77 maps admits such a completion. The two exclusions are independent.

The same argument gives the displayed bounds for \(G_1\) or \(G_1,G_2\), but not yet a zero kernel there. It neither selects the correct physical source gauge symmetry nor proves source charge descent. It also does not allow cancellation by different momentum-degree families of \(A\), or provide a new physical off-shell \(F,K\) construction.

The remaining 14 resident groups that meet the vector-channel leading kernel are scheduled on Stonkbot, separately from the canonical cubic worker. The queue uses the already parity-tested resident implementation and checks device memory before starting each group. It can stop at a completed-group boundary if a vector-channel rank-77 certificate is obtained earlier.

The [scalar-preserving source audit](physical-fk-source-vector-cyclicity-and-scalar-gauge-20261119.md) classifies the central-polynomial parameter kernel for the same first-derivative substitutions. It consists of free two-form and five-form inputs and a Koszul-generated transverse vector input. The verified joint lower bound on the original two-form and five-form rows is 75 at all three primes, with no survivor certified. The corrected actual-row convention gives an exact one-lowest-seed reduction for each of these three channels when the response is uncompressed.

The [final group-30 replay](physical-fk-77-scalar-preserving-no-go-20261119.md) proves rank 77 independently for the free one-form and free five-form channels. The five-form channel preserves the scalar semi-prepotential exactly, so it gives a stronger conditional exclusion than the earlier (G_3,G_4) minors. The earlier partial rank values above are historical.
