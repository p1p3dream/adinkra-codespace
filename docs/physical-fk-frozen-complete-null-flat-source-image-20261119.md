# Complete frozen null-flat matter image and its normal obstruction

19 November 2026. At nonzero null momentum, the unchanged frozen source reaches the **entire 757,202,944-dimensional strict null-flat three-form space** at fixed ordinary quotient metric, on the regular PBW carrier. Neither hook is imposed. Every such matter direction vanishes when reduced from an ordinary flat lift modulo \(q^2\), where \(q=p^2\). The result describes exactly what the source can do on the shell and why those directions still do not give a polynomial off-shell gauge arrow \(K\).

## Exact completion at grade 23

The [complete strict target calculation](physical-fk-frozen-null-flat-matter-kernel-20261119.md) places all reduced flat matter in source grades 23, 25, 27, 29 and 31. The four higher source grades had already reached their exact capacities. The [initial grade-23 prefix](physical-fk-frozen-grade23-literal-prefix-20261119.md) left some exterior-degree-12 flat directions untested.

The independent [ordinary grade-23 curvature certificate](physical-fk-frozen-null-full-source-grade23-20261119.md) fills the entire strict curvature image. The difference between the literal and curvature characters is the strict flat character. It has support in just **26** highest weights. All 26 literal blocks now attain their highest-weight ceilings on the 4090. This completes the flat directions at fixed metric, even without waiting for a second raw rank test on highest weights where the curvature certificate already fills the whole literal target. The [compact replay archive](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-flat-source-all-grades-20261119/grade23-flat-support-replay.tar.zst) preserves those 26 actual input matrices and projector plans. The [grade-23 rank seal](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-flat-source-all-grades-20261119/grade23-sealed.json) checks the complete literal rank **53,498,880** on a minimal active column, or **13,695,713,280** on the regular PBW carrier.

The [direct continuation through all 105 sectors](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-flat-source-all-grades-20261119/grade23-direct-all105-sealed.json) independently reaches the same complete literal rank without relying on the curvature-only certificate to fill any weight spaces.

| Grade | Exact reachable null-flat matter rank on the regular carrier |
|---:|---:|
| 23 | 262,406,144 |
| 25 | 322,961,408 |
| 27 | 140,574,720 |
| 29 | 28,901,376 |
| 31 | 2,359,296 |
| **Total** | **757,202,944** |

## Image on every smooth normal thickening

On a smooth normal chart let \(R=k[[q]]\) and write the literal precursor as \(\Phi=(\overline h,A_3)\). Here \(\overline h\) is the metric modulo its ordinary vector gradient. The ordinary curvature map is \(F_{\rm ord}=U\Phi\): \(U\) is the identity on \(\overline h\) and takes the two strict matter curls. Write \(\mathcal N=\ker U_0\), where the zero subscript denotes reduction modulo \(q\). Thus \(\mathcal N\) consists of the strict flat matter directions with zero quotient metric.

The new source rank proves a short exact sequence
\[
0\longrightarrow\ker\Phi_0\longrightarrow\ker F_{{\rm ord},0}
\xrightarrow{\;\Phi_0\;}\mathcal N\longrightarrow0.
\]
The statement transports to every nonzero null momentum in the complex chart by Lorentz covariance. It is a local statement on the smooth shell, not a polynomial surjectivity claim at the vertex.

The [strict elementary-divisor theorem](physical-fk-frozen-strict-normal-elementary-divisors-20261119.md) says that \(U\) has no nonzero factor with exponent greater than one. Thus on \(R/(q^n)\) a flat precursor must be in \(q^{n-1}\mathcal N\). Conversely, take any \(a_0\in\mathcal N\), choose an actual source value \(x_0\) with \(\Phi_0x_0=a_0\), and lift it arbitrarily to \(x\). Then \(q^{n-1}x\) is flat modulo \(q^n\) and has precursor \(q^{n-1}a_0\). The image of the actual flat source on every thickening is therefore **exactly** \(q^{n-1}\mathcal N\). In particular no nonzero reduced matter value is the reduction of a flat lift even modulo \(q^2\).

## The strict normal factors split off as central modules

Over the same normal discrete valuation ring, \(U\) is injective, so the composite gives the exact sequence
\[
0\longrightarrow \operatorname{coker}\Phi
\xrightarrow{\;U\;} \operatorname{coker} F_{\rm ord}
\longrightarrow \operatorname{coker}U\longrightarrow0.
\]
The torsion of \(\operatorname{coker}U\) is killed by \(q\), and its free quotient splits over \(R\). Consider a torsion class represented by \(y\) with \(qy=Ua\). Then \(a_0\in\mathcal N\). By the new reachability result there is a source lift \(x\) with \(\Phi x=a+qb\). Hence \(F_{\rm ord}x=q(y+Ub)\), and the class of \(y+Ub\) in \(\operatorname{coker}F_{\rm ord}\) is killed by \(q\) and projects to the original class of \(y\). Lifting a basis of the strict torsion in this way gives an \(R\)-linear section. Together with the free section this proves
\[
\operatorname{coker}F_{\rm ord}\cong
\operatorname{coker}\Phi\oplus\operatorname{coker}U
\qquad\text{as central }R\text{-modules}.
\]

Consequently the positive Smith factors of the original ordinary map are **the literal precursor's positive factors plus exactly 757,202,944 copies of \(q\)** from the strict projection. No factor with exponent two or higher originates in the strict projection. The remaining source-dependent factors are not counted here. This central-module splitting does not assert a right-PBW or Lorentz-equivariant splitting, and does not change the known absence of the independent polynomial matter gauge arrows.

The [all-grades seal](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-null-flat-source-all-grades-20261119/sealed.json) binds all five actual source capacities and the strict target and normal certificates.

The [global strict flat gauge boundary](physical-fk-frozen-flat-gauge-vertex-bound-20261119.md) separates the result away from the vertex from the actual full-shell polynomial image. Its exact boundary determines which strict torsion directions lift through each normal thickening and proves that the entire finite vertex discrepancy is killed by \(\mathfrak m^{17}\). It does not establish global splitting or an ordinary off-shell gauge arrow.
