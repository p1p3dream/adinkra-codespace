# Exact annihilator slice for the metric first-r cubic column

**Result.** A single value in the **full** minimal quotient satisfies the actual cubic column and an exact structural subset of the charge annihilator: all words in the seventh radical ideal power, and the six-letter relations for spectator covectors that annihilate the radical labels in the word. This is not a pass of the full annihilator. The first untested structural rows reduce to the literal five-radical coefficient of the metric representative on the pure active slice. A commutator identity also eliminates gauge-preimage reconstruction from the residual for any certified annihilator element.

## Literal setup and full freedom

Use \(x=\Phi(\ell\otimes\ell)\), \(w=[x]\in W\), \(q:W\to U=W/P\), and \(\mathscr C\) the actual fixed-null charge algebra. All classes use the complete minimal gauge image \(G=d_k A^2\). Put \(I=\operatorname{Ann}_{\mathscr C}(w)\). If \(a\in I\) is homogeneous, \(ax=d_k\beta_a\); the intrinsic \(W\)-valued gauge restriction is
\[
 \widehat f_\alpha(ax)=-[\alpha(\lambda)\beta_a]_W .
\]
Here \(H^2=0\) makes this independent of \(\beta_a\), since \(\lambda\)-multiplication commutes with \(d_k\). The condition on a \(W\)-valued extension at \(x\), with value \(u_\alpha\), is exactly
\[
 (-1)^{|a|}a u_\alpha=\widehat f_\alpha(ax).
\]
This retains all freedoms. These equations are precisely the well-definedness conditions on \(G+\mathscr C x\), and any such map extends to the full raw field module by injectivity of \(W\), using parity shifts for odd maps. Projection to \(U\) loses no allowed charge-linear choices: lift one true restriction extension, then lift each \(U\)-valued difference through \(W\to U\) using projectivity of \(W\) on the quotient domain. Compact covariance, if required, can be imposed separately by averaging.

For the Jordan column, \(N^3x=-3\Phi(k\odot e)\) has the actual parameter \(\beta_3=\Phi(-3e)\) in the vector gauge summand, with \(G_{\rm met}(v)=k\odot v\). In particular the cubic target is
\[
 (b_3)_\alpha=-q[\alpha(\lambda)\beta_3]_W
            =-q[\Theta_\alpha N^3x]_W .
\]
This is a genuine gauge preimage of the **rotation** column, not a claim that \(N^3\) is an element of the charge algebra. The comparison, gauge normalization and tensor powers are those of the [first-r metric gate](p05_full32_nonminimal_bar_free_first_r-20261203.md).

## Remove the preimage from each certified charge row

Write \(\Theta_\alpha=m_{\alpha(\theta)}\) and define the right graded commutator
\[
 \partial_\alpha a=[a,\Theta_\alpha]_{\rm gr}
                   =a\Theta_\alpha-(-1)^{|a|}\Theta_\alpha a .
\]
On a charge generator it is its pairing with \(\alpha\); on a word it removes one letter with the sign for the suffix. It descends through the Clifford relations. Because \(ax=d_k\beta_a\), the identity
\(d_k\Theta_\alpha\beta_a=\alpha(\lambda)\beta_a-\Theta_\alpha ax\)
gives \(\widehat f_\alpha(ax)=-[\Theta_\alpha ax]_W\), with no choice of preimage on the right. Thus set
\[
 u_\alpha=-[\Theta_\alpha x]_W+v_\alpha .
\]
On the **same** \(u\) variables the exact annihilator and cubic tests become
\[
 a v_\alpha=(\partial_\alpha a)w\quad(a\in I),\qquad
 \mathcal N^3q(v)=0 .
\]
The second equality follows from the full covariance of theta multiplication with the spin spectator, so that \(\mathcal N^3 q(-[\Theta x])=b_3\) before any ordinary component projection. These are still necessary column tests, not the full nine-direction covariant-extension equations. The reformulation only avoids finding \(\beta_a\) once \(a\in I\) is verified; it cannot certify annihilator membership itself.

## Exact high-word subset, with no projection

Normalize the frame boost by \(k\mapsto s^2k,\ell\mapsto s^{-2}\ell\). The metric tensor \(\ell\otimes\ell\) has weight \(-4\). Each momentum-degree \(m\) term of its literal finite comparison has \(\lambda^3\theta^{3+2m}\) by the [comparison degree rule](../../adynkra-11d-source-pairing-degree-gate-20260913.md). If \(c\) counts all radical lambda and theta factors, that term has pullback weight \(6+2m-2c\); covariance gives \(2m-4\). Thus \(c=5\) on the **raw representative**. There can be at most five radical theta factors. Since null radicals act by radical theta derivatives, every word of length six or more kills \(x\) exactly, with genuine charge-row preimage \(\beta_a=0\). The statement persists under left multiplication by any charge. Active letters commute past this radical filtration with the graded signs.

For a word of length at least seven, \(\partial_\alpha\) leaves a word of radical length at least six (including an active-matrix coefficient if present). Thus the common exact choice \(v=0\), or \(u=-[\Theta x]\), satisfies all those rows and the full unprojected cubic column. For a pure six-letter word and an \(\alpha\) annihilating its six radical labels, the commutator is zero, so these rows also pass for that same value \(u\). This includes the entire active spectator block on pure six-letter words. This subset is not an arbitrary fitted collection of representatives; its charge-row gauge preimages are identically zero, and its one cubic gauge preimage is the literal \(\Phi(-3e)\) above.

The first structural rows not covered are six-letter words with a spectator dual to one of their letters. For those, the right side is the class of a definite five-radical derivative of \(x\), with the checked suffix sign. Degree five means it reads **only** the bidegree \(\lambda_{\rm act}^3\theta_{\rm rad}^5\) component of the metric column, with any active theta factors left intact. More precisely the omitted spectator selects an exact five-slot derivative, not the compression of the metric to an ordinary gravitino. To proceed one needs the literal top radical coefficient from the finite comparison (or its genuine \(d_{\rm act}\) gauge-image certificate) and must test those inhomogeneous six-word conditions on the same \(v\) in \(\ker\mathcal N^3q\). Lower-length or mixed annihilator relations are not exhausted by this subset either. The checker verifies the exterior signs and shows that length six with a matching spectator cannot be discarded by degree counting alone. No nonzero five-word value of the actual metric, full annihilator consistency, or bar-free section is inferred.

## A further exact low-theta constraint on any correction column

The cubic condition can be imposed on the raw Euler of the correction, \(Y_\alpha=d_k v_\alpha\), since \(d_k\) kills genuine gauge and commutes with the geometric \(N\). The spin generator \(N=\Gamma(e)\Gamma_k/2\), the opposite \(-\Gamma(e)\Gamma_\ell\), and their commutator form a literal split \(\mathfrak{sl}_2\). The checker verifies that its Cartan generator has weights \(+1\) on radical spin labels and \(-1\) on active ones. On raw polynomial spinor cochain **coordinates** the weights have the opposite signs.

We may take the homogeneous metric component of \(v\). Combine the frame boost with the uniform \(\lambda,\theta\) dilation by \(s^{-1}\); the composite fixes \(d_k\) and measures the radical count with weight \(-2c\). It normalizes the charge algebra and the annihilator of the weight vector \(w\). The rotation and spectator actions are homogeneous for it, so taking the component that contains the prescribed right side preserves both the annihilator equations and the cubic kernel equation. In that component \(v_\alpha\), and hence \(Y_\alpha\), have counts 5 for an active spectator covector and 6 for a radical one, just as \(\Theta_\alpha x\) does. The two covector weights under the **frame boost alone** are \(+1,-1\), respectively. Therefore a theta-degree-\(n\) Euler coefficient of the Hom tensor \(Y\), with lambda degree four, has literal \(\mathfrak{sl}_2\) weight
\[
 (4+n-2\cdot5)-1=(4+n-2\cdot6)+1=n-7 .
\]
These Euler coefficients have odd theta parity. In a finite-dimensional \(\mathfrak{sl}_2\) module the third raising power is injective at weight \(\le-3\), including on the polynomial pure-spinor quotient, which is Lorentz-stable before inserting \(k\). Thus the exact cubic equation forces \(Y\) to have zero theta-degree-one and theta-degree-three coefficients. No such argument kills degree five or seven. In particular the six-word rows that remove six theta factors see the degree-seven or higher Euler coefficients, so this low-degree constraint is not a contradiction.

[Exact exterior-word receipt](p05_full32_nonminimal_metric_annihilator_slice-20261203.json) |
[Small checker](../../../scripts/offshell11/p05_full32_nonminimal_metric_annihilator_slice.py).
