# Opposite-slot BRST integration by parts for all pole-free polynomials

**Result.** For the actual regulated nonminimal measure, \(Q_p\) and \(Q_{-p}\) obey graded integration by parts on the entire admitted pole-free polynomial domain, at every antiholomorphic form degree. The proof neither assumes cocycles nor restricts inputs to compact support. In particular an arbitrary polynomial gauge shift of the opposite test pairs to zero with \(Q_p X\). This settles the free BRST integration-by-parts gate, not the regulator-corrected rigid Ward identities.

## 1. Measure and integrand on the actual contour

Use the [same polynomial domain](p05_full32_polynomial_nonminimal_domain-20261203.md) and \(\bar\lambda=\lambda^*\) contour. An input is a finite polynomial in \(\lambda,\bar\lambda,\theta,r\) restricted to the regular locus of the reduced pure-spinor cone, with \(r=d\bar\lambda\). A representative with r-degree above 23 vanishes there; no independent singular-locus data are included. Differential form degree is not ghost number. All statements are multilinear in external polarizations, with total Grassmann parity used for signs.

Cederwall and Karlsson's [measure formulas (2.21), (2.22), (2.25), (2.27)](https://arxiv.org/pdf/1212.5175) give the essential distinction: the pair \([d\bar\lambda][dr]\), with its coordinate factors combined, integrates the top antiholomorphic form. It does not add a second rational measure to that form. After the full 32-variable Berezin integral the functional is
\[
 \tau_{\cal N}(F)=
 \int_{\mathcal P_{\rm sm}}\Omega\wedge
   [\,\textstyle\int d^{32}\theta\,{\cal N}F\,]_{(0,23)} .
\]
The holomorphic measure is the actual \(\Omega=[d\lambda]\). In the projected tensor equation, the degree-seven coefficients \(f_A\) satisfy \(f_A\Omega=\omega_A\), with \(\omega_A\) ambient constant-coefficient 23-forms restricted to the cone. Thus \(\Omega\) is a rational top form on the cone with dilation weight \(23-7=16\), regular and nonvanishing on the smooth orbit. This use of the tensor equation is distinct from inserting a minimal trace. In particular the separate coordinate expressions for \([d\bar\lambda]\) and \([dr]\) must not be used to assign a pole to their combined Dolbeault operation.

Fix the odd order with \(q=\lambda\partial_\theta\), \(s=\bar\partial\), \(Q_0=q+s\), and let
\[
 \xi=\langle\lambda,\bar\lambda\rangle,\qquad
 \Xi=\bar\lambda_\alpha\theta^\alpha,\qquad
 {\cal N}=e^{-Q_0\Xi}=e^{-\xi}\exp(-r_\alpha\theta^\alpha).
\]
This is the [standard Gaussian and nilpotent regulator in Cederwall, §2.3](https://arxiv.org/pdf/0912.1814#page=9) in left-derivative ordering; keep the same order in \(Q_0\Xi\) and its regulator. In particular \(s\xi=\lambda r\), \(q(r\theta)=-r\lambda\), and \(Q_0{\cal N}=0\). The nilpotent exponential is a finite polynomial on the contour.

## 2. Pull back the measure without introducing form poles

Let \(X\) be the projectivized cone and \(\widetilde X\) its blowup along the special orbit \(O_{15}\). By [Movshev, Propositions 9 and 11, Corollary 24 and Propositions 36 and 39](https://arxiv.org/html/1105.0127), this resolves the transverse Plücker cone, \(\widetilde X\) is smooth and projective, and \(K_X=\mathcal O_X(-16)\) as an invertible dualizing sheaf. Let \(M\) be the total space of the pulled-back tautological line, \(\pi:M\to\mathcal P\). It is a proper modification: the total tautological line over \(X\) is the closed incidence inside \(X\times\mathbb C^{32}\), and pulling it back along the projective resolution preserves properness of the projection to the cone. The map is an isomorphism on the smooth nonzero locus.

The pulled-back holomorphic measure has two explicit vanishing orders, rather than a pole:

* **Fibre zero section:** on a projective trivialization write \(\lambda=u\,\ell(z)\), with \(u\) the tautological fibre coordinate and \(\ell\) the local holomorphic section. A top form of weight 16 has \(u^{15}du\wedge\eta(z)\) on \(u\ne0\). The locally chosen \(\eta\) is a generator of the projective dualizing sheaf times a unit: on the regular orbit the ratio with a local generator and its inverse are regular, and projective normality extends both across the codimension-seven special orbit. This argument uses the **actual** rational \(\Omega\) and its weight, not the choice of an unrelated resolving volume.
* **Exceptional divisor over \(O_{15}\):** the transverse algebra is the Plücker cone over \(\operatorname{Gr}(2,5)\). The determinant of \(T\operatorname{Gr}=\operatorname{Hom}(S,Q)\) gives \(K_{\operatorname{Gr}}=\mathcal O(-5)\). For a pivot \(P_{ij}=v\), the independent transverse coordinates are \(v,\ v x_1,\ldots,v x_3,\ v y_1,\ldots,v y_3\), after orienting the two pivot rows. On \(v\ne0\) the homogeneous transverse canonical generator has the coordinate volume divided by \(v^2\): its weight is \(7-2=5\), or equivalently it equals \(v^4 dv\wedge d^3x\wedge d^3y\) in the tautological line trivialization of \(K_{\operatorname{Gr}}\). These local weight-five generators glue across pivots by the Grassmannian canonical transition. The seven-coordinate wedge pulls back with the factor \(v^6\); hence the net order is **four** on every one of the ten charts, as checked in the receipt. Tensoring with the smooth orbit volume and multiplying by units preserves this order.

Thus in a local joint chart the coefficient of the lifted holomorphic form contains \(u^{15}v^4\) times a holomorphic unit, in regular top coordinates. Every polynomial \(\bar\lambda\)-coefficient and every wedge of \(r_\alpha\) pulls back smoothly via the actual map: in particular \(r_\alpha\mapsto d\overline{u\,\ell_\alpha}\), not a normalized tangent basis divided by a Plücker minor. This holds for all exterior degrees, including a degree-22 primitive in an exceptional chart where the number of independent ambient pullback forms drops. Pullback commutes with \(\bar\partial\). The exceptional sets carry no additional integral because the pulled-back top form is smooth and they have real measure zero. The resolution only justifies integration; it does not change the state domain.

## 3. Stokes with no inner boundary and a controlled outer cutoff

Take any polynomial \(F\) at net zero momentum. Since the regulator is \(Q_0\)-closed, \({\cal N}Q_0 F=Q_0({\cal N}F)\). The \(q\) term integrates to zero already in the full Berezin integral, for every r-degree, because it is a sum of \(\theta\)-derivatives. Put
\[
 B_{22}=[\,\textstyle\int d^{32}\theta\,{\cal N}F\,]_{(0,22)} .
\]
The surviving term is \(\Omega\wedge\bar\partial B_{22}\), or \(d(\Omega\wedge B_{22})\) up to the fixed overall orientation sign. There is no \(\partial B_{22}\) contribution after wedging with the holomorphic top form. A term of \(F\) of r-degree \(m\le22\) can enter this primitive only through the regulator term of degree \(22-m\); \(m=23\) supplies no primitive. This argument does not discard any r-degree in the input trace itself.

The pulled-back form \(\pi^*(\Omega\wedge B_{22})\) is smooth on the entire \(M\), including the intersection of the two divisors above. For an outer cutoff use \(\chi_R(\rho)=\chi(\rho/R)\), \(\rho=\|\lambda\|\), equal to one near \(\rho=0\), changing only on \(R\le\rho\le2R\). The zero section is interior to the Stokes integration, not a boundary; no singular-tube cutoff is needed. Properness gives compact support to the cutoff on \(M\).

For the outer term, \(M\setminus\{u=0\}\) is the radial product of \((0,\infty)\) and its compact resolved unit circle bundle \(\rho=1\). Apart from the Gaussian each homogeneous term of the flux form has scaling weight \(h=16+22+a+b\), for degrees \(a,b\ge0\) of the scalar coefficients in \(\lambda,\bar\lambda\). All angular factors are smooth on the compact unit model, including the exceptional direction at \(\rho=1\). On scaling the annulus back to \(1\le\rho\le2\), the integral with \(d\chi_R\) is bounded by \(C R^h e^{-R^2}\) for that term. There are finitely many terms, so the cutoff error tends to zero. The same bound with antiholomorphic degree 23, and additional polynomial factors when the Gaussian is differentiated, proves absolute convergence at infinity of the original terms. At finite radius smoothness and properness give local absolute integrability; if one chooses an inner radial cutoff instead, the flux estimate is \(O(\epsilon^{38})\) or better. It follows that
\[
 \tau_{\cal N}(Q_0 F)=0 .
\]

## 4. Opposite-slot identity and scope

At fixed \(p,-p\) with the momentum delta stripped, take homogeneous polynomial inputs \(U_{-p},V_p\). With the total odd signs,
\[
 (Q_{-p}U)V+(-1)^{|U|}U(Q_p V)=Q_0(UV).
\]
The two opposite momentum wedge terms cancel because their common multiplier is odd; the \(\lambda\partial_\theta+\bar\partial\) terms are derivations. The integrated identity is therefore
\[
 \tau_{\cal N}((Q_{-p}U)V)
 +(-1)^{|U|}\tau_{\cal N}(UQ_pV)=0 .
\]
In particular \(\tau_{\cal N}((Q_{-p}\Lambda) Q_p X)=0\) for every admissible polynomial parameter and field by \(Q_p^2=0\), not because a test is assumed closed or supported away from the singular sets. With the [existing polynomial separation](p05_full32_polynomial_nonminimal_domain-20261203.md), the free polarized equation detects the actual \(Q_p X\) and admits arbitrary polynomial opposite tests modulo their genuine gauge. The prior algebraic contraction and first normal are unchanged. No completion, inverse-pole domain, bounded duality, rigid supersymmetry regulator correction, or nonlinear vertex with additional singular factors is covered.

[Exact chart and grading receipt](p05_full32_nonminimal_polynomial_no_flux-20261203.json) |
[Checker](../../../scripts/offshell11/p05_full32_nonminimal_polynomial_no_flux.py).
