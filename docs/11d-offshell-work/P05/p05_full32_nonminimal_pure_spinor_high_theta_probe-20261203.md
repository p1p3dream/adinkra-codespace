# A polynomial nonminimal variation detects the high-theta free pure-spinor probe

**Result.** The specified \(X=\lambda_{24}^{3}\Theta\), \(\Theta=\theta^1\cdots\theta^{32}\), is detected by a pole-free, ghost-number-three nonminimal variation in the actual regulated free 11D quadratic action. The polarized kinetic pairing is a convergent strictly positive bosonic integral after a fixed choice of orientation and normalization. No density assertion about a completed space of fields is needed. This tests one off-shell direction of the free BV superfield, not an ordinary irreducible prepotential or a physical mode.

## 1. Action, domain and nonminimal measure

Use the free quadratic term \(S_0\propto\int[dZ]\,\Psi Q\Psi\) with \(Q=\lambda D+r\,\partial_{\bar\lambda}\), not the minimal top-cohomology trace. On the integration contour \(\bar\lambda=\lambda^*\), \(\lambda\) belongs to the complex 23-dimensional pure-spinor cone, and \(r\) is an odd antiholomorphic tangent differential with \(\bar\lambda\Gamma^a r=0\). The ghost numbers are \(+1,-1,0,0\) for \(\lambda,\bar\lambda,r,\theta\), respectively. The source is the unrestricted ghost-number-three superfield for this free variation, not its on-shell cohomology representative. The regulator in the published action is \(\mathcal N=\exp(-\xi-r\theta)\), up to the order/sign convention for its nilpotent term, with \(\xi=\lambda\bar\lambda>0\) off the tip. Sources: [Cederwall, §§2.2, 2.3 and 4.1](https://arxiv.org/pdf/0912.1814); [Berkovits and Guillen, §4.2, Eqs. (4.5)–(4.7)](https://arxiv.org/pdf/1804.06979).

On the smooth locus let \(\Omega\) be the holomorphic top form denoted \([d\lambda]\) in the source. In Dolbeault notation the product \([d\bar\lambda][dr]\) integrates the top \((0,23)\) coefficient as an actual antiholomorphic form. Thus integration after theta saturation is \(\int\Omega\wedge\) that form. In particular there is no additional projection onto theta degree nine in this operation. This is the Dolbeault form of the actual three pure-spinor measure factors, not a new choice of nonminimal trace. [Cederwall and Karlsson, Eqs. (2.21)–(2.28)](https://arxiv.org/pdf/1212.5175).

Take as admissible variations the pole-free polynomials in the constrained coordinates with the stated regulator and convergent polarized integral. External spacetime modes are understood as momenta \(p,-p\) with the momentum delta stripped, or as wave packets. One can also use compactly supported smooth Dolbeault variations away from the singular set, as a smaller no-boundary test domain. Neither a completion of this domain nor density in any Hilbert source norm is invoked.

## 2. A polynomial ghost-three variation

Use the projected degree-seven polynomials \(f_A(\lambda)\) from the actual measure tensor in Eq. (2.8) of [Cederwall's construction](https://arxiv.org/pdf/0912.1814#page=7) (the projected \((02003)\) components). The measure identity is
\[
 \omega_A=f_A(\lambda)\Omega ,
\]
where \(\omega_A\) is a constant-coefficient ambient holomorphic 23-form restricted to the cone. This is the content of \([d\lambda](\lambda^7)_A=\star\bar T_A(d\lambda)^{23}\); using the projected components matters. Choose a fixed Hermitian basis for that index and use all its components. Their forms are not identically zero on the generic smooth stratum, since they give the nonzero measure there. The dual form \(\overline{\omega_A}(r)\) means \(\overline{\omega_A}\) evaluated with \(d\bar\lambda\) replaced by the constrained odd tangent variables \(r\). In particular it is an ambient constant-coefficient exterior polynomial in \(r\), with no inverse functions.

At opposite momentum take the internal polarization
\[
 Y = \theta^{24}\,\bar\lambda_{24}^{\,4}
       \sum_A f_A(\lambda)\,\overline{\omega_A}(r).
\]
Its \(r\)-degree is exactly 23, and the ghost number is \(7-4=3\). It is an honest polynomial on the constrained variables at a point, with no pole at the cone tip or at the special rank locus. Neither \(Y\) nor the off-shell \(X\) is required to be \(Q\)-closed. If total odd \(\Psi\) parity is kept in the polarized action, attach independent odd coefficient parameters to these even monomials and extract their bilinear coefficient. Both polarizations then have component ghost zero. This does not assign any antifield the role of an ordinary auxiliary.

## 3. Exact saturation and nonzero integral

At fixed \(p\) on the normal trait, including at its null point, the momentum-dependent part of \(D\) multiplies \(\Theta\) by a theta-linear term and is zero. The \(r\,\partial_{\bar\lambda}\) term is zero on \(X\). With left odd derivatives,
\[
 Q_p X=\lambda_{24}^{3}\sum_a\lambda_a\partial_{\theta^a}\Theta\ne0,
 \qquad \theta^{24}Q_p X=\lambda_{24}^{4}\Theta .
\]
In the second equality only the \(a=24\) term survives. Since \(Y\) already has \(r\)-degree 23, every regulator term of positive \(r\)-degree vanishes for this pair. The product already has theta degree 32, so no regulator theta saturation is needed. After the full Berezin integrations the regulated pairing is, up to a fixed nonzero overall normalization and convention for orientation,
\[
 \langle Y_{-p},Q_p X_p\rangle
 = \int_{\mathcal P_{\mathrm{sm}}}
       e^{-\xi} |\lambda_{24}|^8
       \sum_A i^{23^2}\omega_A\wedge\overline{\omega_A}.
\]
After orienting each complex chart this integrand is nonnegative. The linear coordinate \(\lambda_{24}\) does not vanish identically on the generic pure-spinor cone (its nonzero Spin(11)-invariant span is the irreducible ambient spin representation). It is therefore nonzero on an open patch of the generic stratum where a measure form \(\omega_A\) is nonzero. The displayed integral is strictly positive.

Convergence at finite \(\lambda\) follows because the \(\omega_A\) are restrictions of constant-coefficient ambient forms: their positive densities are bounded by a constant times induced Euclidean volume on the regular locus, which is locally finite on the algebraic cone, including near the special locus. There is no blow-up from a division by \(\Omega\), \(\xi\) or the special-locus invariant. Cone scaling gives radial degree \(45+8=53\) in \(d\rho\) for \(\rho=\sqrt{\xi}\), and the Gaussian ensures convergence at infinity. These are stronger regularity conditions than allowing the singular factors discussed for other operators in [Cederwall, §2.3](https://arxiv.org/pdf/0912.1814#page=9). Alternatively, multiply \(Y\) by a nonnegative ghost-neutral smooth cutoff supported on a compact annulus of the regular locus and positive on the above patch; it leaves a strictly positive integral and avoids all possible singular boundaries. A cutoff can be taken invariant under the compact ghost phase so it does not change ghost number. The polynomial construction does not require such a cutoff or a smooth-density hypothesis.

## 4. True gauge and the scope of the result

The free gauge image is \(Q\Lambda\) with \(\Lambda\) of ghost number two, with the corresponding reducibility where applicable. It is not the kernel of the minimal trace and is not dismissal of the nonminimal variations as auxiliary by definition. Since \(Q^2=0\), \(Q_p X\ne0\) already excludes \(X\) from the free gauge image. In the opposite test slot, \(Q\)-exact shifts integrate to zero against \(Q_pX\) on the no-flux domain by the \(Q\)-closed regulator, nilpotence, and integration by parts. Compactly supported gauge parameters on the smooth locus suffice for this statement; if singular gauge parameters are allowed, the no-flux hypothesis must be imposed separately. No cohomology or density theorem for an unrestricted singular completion is used.

A minimal trace supported in theta degree nine misses \(QX\) when paired with minimal polynomial theta variations because its degree starts at 31. The nonminimal regulated pairing is not that trace on off-shell variations. This one detection supplies neither a nondegeneracy theorem on the completed source space nor an ordinary off-shell irreducible 11D supergravity construction.
