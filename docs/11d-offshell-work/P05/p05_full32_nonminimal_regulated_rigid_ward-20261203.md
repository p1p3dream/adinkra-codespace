# Exact rigid Ward identity on the pole-free nonminimal polynomial domain

**Changed hypothesis:** at fixed ghost number the nonminimal field space need not have finite rank. This is a free superfield control, not an ordinary finite auxiliary-field solution. Use the [archived polynomial domain and its contraction](p05_full32_polynomial_nonminimal_domain-20261203.md), and the nonminimal regulator of [Cederwall, §§2.2–2.3](https://arxiv.org/pdf/0912.1814).

Write the regulator as \(N=\exp(-\lambda\bar\lambda-r_\alpha\theta^\alpha)\), with left odd derivatives and \(r\) ordered to the left. Let \(Q_p=\lambda^\alpha D_{\alpha,p}+r_\alpha\partial_{\bar\lambda_\alpha}\), and let \(S_{\alpha,p}\) be the bare rigid charge anticommuting with \(Q_p\). On a product of opposite-momentum fields the two momentum terms in the graded rigid Leibniz rule cancel. On the regulator itself use the zero-momentum charge \(S_{\alpha,0}=\partial_{\theta^\alpha}\), so that \(N^{-1}S_{\alpha,0}N=r_\alpha\).

Use the following regular operators on each input, including on gauge parameters:
\[
 \widehat S_{\alpha,p}= S_{\alpha,p}+\tfrac12\,m_{r_\alpha},
\]
where \(m\) denotes left multiplication. The coefficient is fixed by the weighted product rule with two inputs. It does not involve division by a pure-spinor coordinate and does not require that multiplication by the Gaussian be an endomorphism of the polynomial domain. All 32 operators preserve ghost degree and pole-free polynomiality. Multiplication by \(r_\alpha\) graded-anticommutes with the bare rigid charges and with the other odd multiplications. Its graded anticommutator with \(Q_p\) vanishes because \(Q_0r_\alpha=0\). Thus the full rigid anticommutators are unchanged, \(\{Q_p,\widehat S_{\alpha,p}\}=0\), and the actual gauge image is preserved on unrestricted inputs. On closed states \(r_\alpha X=Q_p(\bar\lambda_\alpha X)\), so the action on physical cohomology is exactly the original one.

For a homogeneous \(Y_{-p}\) and \(Z_p\) the identity, prior to the pure-spinor integration, is
\[
 N\big((\widehat S_{\alpha,-p}Y)Z+(-1)^{|Y|}Y(\widehat S_{\alpha,p}Z)\big)
    =\partial_{\theta^\alpha}(NYZ).
\]
Full Berezin integration over \(\theta\) kills the right side coefficientwise. Set \(Z=Q_p X\) and use the anticommutation above for the suspended kinetic Ward identity; no field equation is used. This uses only the theta-independent bare measure and the admissibility of the original polynomial integral. It does not perform a barred-coordinate integration by parts. Independence under a gauge variation in the **test** slot still needs that separate no-flux argument on the stated domain. No claim of a perfect isomorphism with the entire algebraic dual or of a noncompact contour deformation is required.

The full unrestricted polynomial field quotient is not made irreducible by this operation. The positive nonminimal-count filtration is stable: \(Q\) preserves the count, and the rigid correction raises it by one. There are nongauge fields of positive count: for a minimal polynomial \(X\) with \(Q_pX\ne0\), the \(r\)-degree-zero part of \(Q_p((\lambda\bar\lambda)X)\) equals \((\lambda\bar\lambda)Q_pX\), nonzero on the generic smooth contour. The positive-count quotient misses the nonboundary minimal wave, as follows by degree-zero projection. The single-wave result is about solutions, not unrestricted fields. This control illustrates exactly why an infinite weakly paired complex does not contradict the [finite-action obstruction](p05_full32_finite_quadratic_action_boundary-20261203.md).
