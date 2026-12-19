# The required bottom curvature forces deeper frozen source terms

19 November 2026. The top curvature of a normalized physical generator cannot be supplied on its own. In each ordinary curvature sector a nonzero exterior-degree-32 coefficient forces a nonzero exterior-degree-16 coefficient. This excludes complete normalized Maxwell and Rarita lifts with source momentum degree at most five, and excludes a complete normalized Einstein lift with source momentum degree at most eight. This is a necessity in the frozen source, not an existence theorem at the next degree.

## Bottom and top in the selected null module

At the reference nonzero null point the [selected target](physical-fk-frozen-null-top-volume-readout-20261119.md) lies in the socle of the radical exterior algebra. Factor out its degree-16 radical volume. The remaining active Clifford algebra is a full matrix algebra on 256 Fock states. For every curvature component the matrix is a normalized left field vector times the common right covector.

The active volume \(\Omega=D_0\cdots D_{15}\) has square one. Its action is \(+1\) on the even left vectors for the metric and four-form and \(-1\) on the odd left vectors for Rarita, in the reference convention. The coefficient of the identity is the ordinary trace divided by 256. The coefficient of the active volume is the trace against \(\Omega^{-1}\) divided by 256. On these left vectors the two functionals differ only by the sector sign. Restoring the radical volume identifies them as exterior-degree-16 and degree-32 readouts.

The replay verifies the 256 active volume actions, the chirality of all 2,408 nonzero left field cells and all 65,536 oriented active Hodge pairings. After normalizing the radical volume at the reference momentum, the bottom readout is the corresponding top curvature multiplied by a degree-eight polynomial radical volume, with the sector sign. The polynomial volume comes from the unique highest line of weight \(8\omega_1\) in \(\Lambda^{16}S\): in doubled conventions all sixteen spin weights with first coordinate \(+1\) must occur. This is the dual of the harmonic degree-eight momentum representation. Covariance extends the identity over the smooth shell, and polynomial uniqueness extends it across the vertex. There is no momentum denominator.

## Consequences for the frozen operators

The [homogeneous packet grading](physical-fk-frozen-null-generator-line-lifts-20261119.md) fixes the source weights. The largest possible loss of exterior degree is three for the frame in \(A_3\), four for the frame in \(R_\psi\), and one for the frame in the metric. For the independent scale the corresponding losses are two, three and zero. Central curls do not change exterior degree.

| Normalized sector | Frame exterior degree needed for its bottom | Scale exterior degree needed for its bottom | Source momentum degree needed somewhere in the packet |
|---|---:|---:|---:|
| Maxwell | 19 or lower | 18 or lower | At least 6 |
| Rarita | 20 or lower | 19 or lower | At least 6 |
| Einstein | 17 or lower | 16 | At least 9 |

For the Maxwell scale term there is a sharper open-pair weight restriction: only exterior degree 16 can contribute at the bottom. The other two candidates, degrees 18 and 14, have no source weight compatible with the all-radical output for the corresponding contraction or wedge term. The first possible scalar coefficient degree is therefore eight. Both the 71-input and 176-input Maxwell truncations are too shallow for a complete lift, independent of their ranks in the upper bands.

## The first eligible Maxwell endpoint

The degree-six frame endpoint \(H_{19}\to A_{16}\) is not identically zero pointwise. On the highest-vector null pair, all-radical output and three active contractions leave only 56 open-pair source weight slots in the degree-19 frame. Literal CUDA replay finds 44 nonzero slots at both embeddings of the first prime and in the second prime. The Cartan test also finds two nonzero scalar slots at degree 16.

These pointwise slots need not extend to polynomial covariants. The exact character inventory for \(R_6\otimes\Lambda^4V\) gives four external types and 166 possible degree-19 frame intertwiners. The extremal open-pair weight is Weyl-conjugate to the first highest weight \((10,2,2,2,0)\), which supplies 83 of those intertwiners. That channel is the next targeted test of the global endpoint. No characteristic-zero global endpoint rank has been inferred from the pointwise minors.

The active volume also pairs every degree-\(k\) coefficient with degree \(16-k\) after the radical factor has been removed. Thus, once actual source curvatures are proved to have the correct radical support and separate chirality, the lower halves of their descendant, Euler and metric selector residuals can be recovered from the upper halves. This offers a stopping rule for the lower equation sweep. Neither support nor chirality should be assumed for a generic source candidate.

In the highest-vector Maxwell matter packet the ordinary \(G\) and \(R_\psi\) radical support is already forced by the open-pair grading. Take the fourth doubled Cartan coordinate. Active spin directions have weight \(+1\), radical directions \(-1\), and the fixed momentum has weight \(-2\). A three-form term visible in \(p\wedge A\) cannot contain the minus direction. If it contains the plus direction, its Weyl word would need weight \(r-34\) at exterior degree \(r\), below the smallest spin exterior weight. The surviving form is transverse and its Weyl word has the smallest weight \(r-32\), which means all sixteen radical factors are present. No such word exists for \(r<16\). This also proves ordinary Maxwell Euler vanishes in every band of this covariant packet, since the contraction would need the forbidden plus direction. For \(R_\psi\), the curl similarly removes the longitudinal term and only the transverse vector with radical spinor weight survives. Its Weyl word again has weight \(r-32\). Chirality and the Rarita trace equation remain separate.

[Bottom and endpoint certificates](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-Maxwell-degree27-25-20261119/). These results do not construct off-shell \(K\).
