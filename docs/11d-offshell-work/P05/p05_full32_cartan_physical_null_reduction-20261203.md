# Cartan restriction at null momentum: the exact reduced boundary problem

**Status.** The restriction of the \(A_{234}\) class to the closed Cartan orbit is **not decided here**. There is a bounded, exact reduction of the needed cochain test and an explicit false detector to discard: restriction to the radical-spinor slice makes the class exact, but that restriction does not reflect exactness on the whole Cartan cone. No dense \(\lambda,\theta\) expansion, source-bridge rerun, or measure descent is used.

## 1. The genuine input and its preserved count

Let \(B\) be the homogeneous coordinate ring of the closed Cartan orbit cone in the same spinor embedding. The map from the gravitational ring to \(B\) is the quotient used in the [field-quotient restriction](p05_full32_cartan_restriction_rank-20261203.md). At the fixed null momentum \(k\), the replacement of the coefficient ring commutes with \(Q_k\), because \(Q_k\) only multiplies by \(\lambda\) and acts on \(\theta\). The input is the actual closed finite-circuit representative \(X=\Phi(k)A_{234}\) from the [transverse normal check](p05_full32_pure_spinor_three_form_first_normal-20261203.md), not just its known leading term \(-v^2v^3v^4\), \(v^a=\lambda C\Gamma^a\theta\).

Split both spinor variable spaces into active and radical 16-spaces using the symmetric rank-sixteen null translation matrix. Normalize the boost weights of active variables to \(+1\) and radical variables to \(-1\), so \(t(k)=\lambda C\Gamma(k)\theta\) involves only active variables and has weight \(+2\). Under this boost acting on variables, covariance of the finite circuit sends \(k\) to the correspondingly scaled \(s^2 k\), with \(A_{234}\) unchanged. Its term of momentum degree \(m\) therefore has boost weight \(2m\). The finite-map grading gives exactly \(\lambda^3\theta^{3+2m}\) on that term. If \(r\) of those variables are radical, the boost weight is \(6+2m-2r\). Thus the entire representative belongs to the **radical count three** subcomplex, counting both \(\lambda_{\rm rad}\) and \(\theta_{\rm rad}\). This uses the covariance and grading of the entire circuit, not a conjecture that its first two terms suffice.

Both the Koszul part of \(Q_k\) and \(t(k)\) preserve that count. The Cartan ideal is homogeneous in it, since it is homogeneous in polynomial degree and invariant under the boost torus. Hence a prospective Cartan primitive can be projected into that same count. Different counts need not be solved.

## 2. A slice detector that cannot decide survival

Setting all active \(\lambda\)'s to zero is a chain quotient: \(t(k)\) vanishes there and the differential is just \(q_{\rm rad}=\lambda_{\rm rad}\partial_{\theta_{\rm rad}}\). In the restricted \(X\), all three factors of \(\lambda\) are now radical; the radical count therefore forces **zero radical theta factors**. Its remaining active theta factors are spectators. Consequently the restriction to that slice is exact, with explicit primitive
\[
 \tfrac13\sum_i\theta_{{\rm rad},i}\,
                  \partial_{\lambda_{{\rm rad},i}}\widetilde X .
\]
Here \(\widetilde X\) is any homogeneous polynomial lift of the slice-restricted \(X\) in the radical \(\lambda\)'s with its active theta factors. The Euler identity applies to the lift and survives reduction to the slice ring; no invariance of \(\partial_\lambda\) as a derivation of the quotient is needed. Thus even this natural nonzero-dimensional null slice cannot detect the desired class. It provides no proof of a primitive in \(B\), where the active-pair term and the active \(\lambda\)'s remain.

## 3. Exact active-matrix-unit reduction and finite remaining test

Over \(\mathbb C\), choose a Witt basis \((u_i,v_i)_{i=1}^8\) for the nondegenerate active charge form. Normalize it so the active part of \(Q_k\) is
\[
 \sum_i\big[\lambda_{u_i}(\partial_{\theta_{u_i}}-\theta_{v_i})
                 +\lambda_{v_i}(\partial_{\theta_{v_i}}-\theta_{u_i})\big].
\]
The paired commuting-with-\(Q_k\) spacetime charges in the graded sense are \(S_{u_i}=\partial_{\theta_{u_i}}+\theta_{v_i}\) and \(S_{v_i}=\partial_{\theta_{v_i}}+\theta_{u_i}\), with \(\{S_{u_i},S_{v_j}\}=2\delta_{ij}\). The product of the eight commuting even projectors \(S_{v_i}S_{u_i}/2\) projects to the joint kernel of the \(S_{v_i}\). It commutes with \(Q_k\) and preserves radical count. This is an exact matrix-unit corner in the active \(\operatorname{Mat}_{256}\) action, so it also computes the corresponding cohomology corner, not a quotient by physical gauge.

Write a vector in that joint kernel as
\[
 e^{-\sum_i\theta_{v_i}\theta_{u_i}}\,F(\eta,\theta_{\rm rad}),
 \qquad \eta_i=\theta_{u_i}.
\]
The exponential is finite. Conjugating \(Q_k\) gives the exact reduced differential
\[
 \mathcal D=\sum_i\big(\lambda_{u_i}\partial_{\eta_i}
                           -2\lambda_{v_i}\eta_i\big)
                 +q_{\rm rad}.
\]
Let \(B_{a,r}\) denote the Cartan-ring coefficient space of active \(\lambda\)-degree \(a\) and radical \(\lambda\)-degree \(r\). The entire reduced ghost-\(j\) cochain space needed here is
\[
 \mathcal M^j_3
  = \bigoplus_{r=0}^{\min(j,3)}
     B_{j-r,r}\otimes\Lambda^{3-r}(\theta_{\rm rad})
                      \otimes\Lambda^\bullet(\eta_1,\ldots,\eta_8).
\]
The needed test is whether the projected source line lies in \(\operatorname{im}(\mathcal D:\mathcal M^2_3\to\mathcal M^3_3)\). If \(A_{234}\) itself projects to zero in this particular corner, first apply an active matrix element selecting a nonzero corner of its source orbit; existence follows from the source's one-simple active module, not from a generic-rank assumption. A genuine annihilator of the indicated image evaluating nonzero on that line would prove survival. Conversely a primitive in this reduced system would extend to the entire active orbit by matrix units. The "one simple" argument then distinguishes annihilation versus injection on source \(H^3\), not surjectivity onto target \(H^3\).

For resource scope, the refined coefficient dimensions follow from the Cartan character with one spin weight specialized, [Berkovits and Nekrasov, Eqs. (6.5)–(6.8)](https://arxiv.org/pdf/hep-th/0503075). Expanding the denominator \((1-ts)^{11}(1-t/s)^{11}\) and the displayed numerator through order four gives the following. The cochain dimensions count both parities before any further little-group projection; they are not differential ranks.

| Ghost \(j\) | \(\dim B_{j-r,r}\) in order \(r=0,\ldots,j\) | \(\dim\mathcal M^j_3\) |
|---|---|---:|
| 2 | \(126,210,126\) | \(25{,}030{,}656\) |
| 3 | \(672,1440,1440,672\) | \(146{,}644{,}992\) |
| 4 | \(2772,6930,8910,6930,2772\) | \(648{,}552{,}960\) |

The last column is \(256\sum_{r=0}^{\min(j,3)}\binom{16}{3-r}\dim B_{j-r,r}\). This reduction explains why a dense calculation is still the wrong next step. The exact missing datum is a boundary or dual detector on the **physical projected line in this reduced complex**, or an equivariant comparison deciding it. The Cartan Hilbert numerator and its zero-momentum Euler character do not specify the required null-momentum boundary; the latter includes the \(-2\lambda_v\eta\) term and not just the Kostant/Koszul differential. Nor does the degree-three naked tensor head decide a statement about the full \(\Phi(k)\) representative. There is no conclusion here about the physical class on the whole Cartan cone, its measure, or a splitting of the off-shell field quotient.
