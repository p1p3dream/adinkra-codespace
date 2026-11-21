# The corrected line under the two uncurled origin relations

19 November 2026. The [literal origin witness](physical-fk-corrected-line-origin-flux-20261119.md#an-unsaturated-origin-witness-from-the-actual-candidate) has nonzero four-form curvature and satisfies the specified curvature-level equations. It does not satisfy the two uncurled potential relations together in the actual ordinary gauge quotient. On every uniform origin jet, those relations force a pure-gauge gravitino and zero four-form whenever the metric is a polynomial gradient, as it is for the canonically compensated line.

## Equations and scope

Let \(S=\mathbb Q(i)[p_0,\dots,p_{10}]\), \(\mathfrak m=(p_0,\dots,p_{10})\), and take regular PBW coefficients over \(S/\mathfrak m^n\). The ordinary gauge images are the images of the literal maps \(p\odot\xi\) and \(p\epsilon\), with \((p\odot\xi)_{\mu a}=p_\mu\xi_a+p_a\xi_\mu\). In particular, they are not defined as kernels of curvature maps after specialization.

Impose the uncurled metric and reverse gravitino relations for every charge:
\[
\begin{split}
D_\alpha h+\kappa B_\alpha(\psi)&\in\operatorname{im}(p\odot-),\\
D_\alpha\psi_\mu-\mathcal G_{\alpha\mu}(h)-\lambda\mathcal Q_{\alpha\mu}(G_4)
 &\in\operatorname{im}(p-)_\mu.
\end{split}
\]
Here \(\kappa,\lambda\) are nonzero constants. The literal metric block is \(B_{\alpha,ab}=(C\Gamma_a)_\alpha\psi_b+(C\Gamma_b)_\alpha\psi_a\). The symmetric-frame connection in \(\mathcal G\) is built from \(p_b h_{\mu a}-p_a h_{\mu b}\). Up to a common nonzero normalization, the flux matrix for a spacelike unit \(v\) is
\[
\mathcal Q_v(G_4)=-\Gamma_v\Gamma(G_4)+3\Gamma(\iota_vG_4).
\]
These are uncurled equations **modulo actual image**. Replacing either image condition by its curl is not equivalent on the jet.

## Proof on the full uniform jet

Suppose \(h=p\odot\xi\). Derivatives commute with the central momenta, so \(D_\alpha h\) is a metric gradient. The first equation then puts \(B_\alpha(\psi)\) in the metric gradient image. Expand the regular PBW coefficients by ordinary momentum degree \(d<n\). At each degree the image identity lifts to a polynomial identity
\[
B_\alpha(\psi_d)=p\odot \zeta_{\alpha,d-1}
\]
over \(S\), with zero right side for \(d=0\). This uses only that \(B_\alpha\) is constant in \(p\) and the gauge arrow is homogeneous linear in \(p\). It does not lift the entire coupled differential system.

For any real timelike \(p\), take a spacelike orthonormal basis transverse to \(p\). The diagonal in a transverse direction \(v\) gives \(2C\Gamma_v\psi_{d,v}=0\). Since the matrix is invertible, the corresponding component of \(\psi_d\) vanishes. Thus \(p\wedge\psi_d=0\) on an open set and hence as a polynomial. Koszul exactness for the polynomial momenta gives \(\psi_d=p\epsilon_{d-1}\), also in degree zero where \(\psi_0=0\). Summing yields an actual ordinary gradient in the jet. It follows that \(D_\alpha\psi\) is likewise a gradient. The connection is also an actual gradient, by the identity
\[
p_b h_{\mu a}-p_a h_{\mu b}=p_\mu(p_b\xi_a-p_a\xi_b).
\]

The second relation therefore puts \(\mathcal Q(G_4)\) in the spinor gradient image. Its homogeneous pieces lift separately to polynomial gradient identities just as in the first equation. Evaluate any such identity at timelike \(p\), and select one spacelike unit vector \(v\) transverse to it. Then \(\mathcal Q_v(G_{4,d})=0\). This is an injective map on all 330 four-form components: an index set not containing \(v\) maps to a distinct Clifford degree-five word with coefficient of magnitude one, and an index set containing \(v\) maps to a distinct degree-three word with coefficient of magnitude two. The two Clifford degrees are linearly independent in this spin representation. Covariance gives the same injection in the orthonormal basis adapted to \(p\). Hence \(G_{4,d}=0\) on an open set and identically. This argument applies to each PBW coefficient and every \(d<n\); it uses no inverse momentum in the jet.

The [exact constant-algebra receipt](../results/fk_eq40_20261031/physical-fk-corrected-line-origin-flux-20261119/uncurled-origin-exclusion.json) verifies the pinned charge pairing, all 3,872 Clifford pair actions, and the gradient connection identity. At \(v=e_{10}\) the integer Gram matrix is diagonal, with 210 entries of 32 and 120 entries of 128. The same map agrees with the established null reverse expression on all 84 transverse flux columns for that vector direction. Changing the contraction coefficient from \(+3\) to \(+1\) kills exactly the 120 columns with a \(v\) index, an explicit normalization control.

## Consequence for physical F/K

The canonically compensated 77-column line has \(h=p\odot\xi\) polynomially. Its measured nonzero \(t^3\) flux excludes the literal order-four witness from the simultaneous uncurled system. More generally, on the full uniform multivariate jets the joint uncurled relations force all three ordinary curvatures of this line to vanish.

This does not invalidate the counterexample for the curvature-level equations or claim that the stronger potential-level equations follow from them. It does not cover arbitrary nonuniform central quotients. Nor does it construct the frozen off-shell physical \(F\) or its missing independent matter gauge lift \(K\).

The [nonuniform continuation](physical-fk-corrected-line-arbitrary-origin-20261119.md) proves a weaker vanishing bound on every central coefficient module: the two uncurled equations with an actual gradient metric give \(\mathfrak m^2G_4=\mathfrak m^2R_\psi=0\). It does not extend the zero-curvature statement above to arbitrary nonuniform jets.

A [concrete length-24 central quotient](physical-fk-corrected-line-nonuniform-origin-survivor-20261119.md) demonstrates why the zero-curvature statement cannot be extended to all nonuniform jets. Its cubic socle is nonzero, and the actual gradient image contains all vector entries supported there, so the same literal source now passes both uncurled equations while its four-form remains nonzero.
