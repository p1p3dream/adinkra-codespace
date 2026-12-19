# Exact two-plane remainder after the full single-plane line

The known full-residual single-plane overlap determines an entire radial line, not just six sampled values. With \(p=1+\det U\) and \(q=\operatorname{tr}(U^tU)+2\det U\), the line is \(q=p^2\). In the single-plane rotation \(p=2/(1+t^2)\), so a polynomial extension of that line is
\[
 E(p)=\frac{p^4}{64}\big[p^2 M_0+p(2-p)M_2+(2-p)^2 M_4\big].
\]
The underlying formula is characteristic-zero and the current \(M_i\) values are evaluated modulo the bound prime.

For the full overlap \(f\), \(f-E=(q-p^2)g\). Polynomial divisibility follows because restriction to the continuously parametrized line vanishes; the ordinary total degree of \(g\) is at most four because the highest-degree term of \(q-p^2\) is \(-p^2\). Both \(f\) and \(E\) vanish to weighted order at least four at orientation reversal using weights one and two on \(p,q\). Hence \(g\) has weighted order at least two. The surviving basis consists of 13 monomials \(p^i q^j\) with \(i+j\le4\) and \(i+2j\ge2\).

The checker restricts the original radial functional to \((q-p^2)g\), selects thirteen actual two-plane nodes, and verifies the rational replacement weights on the entire basis. Each chosen \(q-p^2=-(1-\cos^2\theta_1)(1-\cos^2\theta_2)\) is a unit modulo \(65521\). The receipt writes the projected scalar as the weighted sum of thirteen **full** two-plane overlaps plus the known additive residue \(31487\). That additive term differs from the earlier rule's partial sum because the known extension has been moved between the observations. It is not itself the projected scalar. Genuine two-frame averages of the physical residual are still needed.

[Receipt](p05_full32_nonminimal_metric_two_plane_remainder-20261203.json). Checker: p05_full32_nonminimal_metric_two_plane_remainder.py.
