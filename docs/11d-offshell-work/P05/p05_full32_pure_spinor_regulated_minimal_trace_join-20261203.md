# The regulated trace on opposite-momentum minimal polynomial classes

**Result.** The standard regulated nonminimal integral and the sealed minimal trace agree up to **one nonzero scalar** on products of opposite-momentum minimal polynomial cocycles of complementary ghost numbers. The proof constructs a polynomial generator detected by the regulator and removes the possible finite boundary flux on a proper resolution of the cone. No absolute normalization, singular-domain gauge equivalence, or full nonminimal source-space pairing is asserted.

## 1. A polynomial representative from the actual top form

Let \(\mathcal P\) be the affine cone of 11D pure spinors and \(\mathcal P_{\rm sm}\) its smooth locus. Use the actual holomorphic top form \(\Omega=[d\lambda]\), of dilation weight 16, from [Cederwall and Karlsson, Eqs. (2.19), (2.21) and (2.25)](https://arxiv.org/pdf/1212.5175). It is a nowhere-vanishing algebraic top form on the smooth generic cone; the regular part is the cone over the open projective orbit. On it define the tangent multivector
\[
 V\in\Lambda^{23}T\mathcal P_{\rm sm},\qquad \Omega(V)=1.
\]
Its ambient components have degree \(23-16=7\): an ambient tangent vector gains one factor under dilation, while the inverse to \(\Omega\) gains the reciprocal of its weight. These components extend to the affine coordinate ring, not merely to rational functions. Off the tip, normality follows from the local normality of the projective variety and its punctured tautological line. Its singular projective stratum has codimension seven. At the cone tip the bound length-nine free resolution over 32 coordinates gives depth 23; together with normality off the tip this gives Serre's \(R_1,S_2\) criterion on the affine ring. Regular functions on the smooth locus therefore extend across the excluded codimension. This uses [Movshev, Props. 9, 11, 36 and Appendix A](https://arxiv.org/html/1105.0127) and the same [bound Betti premise](../../../results/pure_spinor_explicit_resolution_v1/report.json) as the sealed minimal comparison.

Identify the theta exterior algebra with exterior covectors on the ambient spinor space, and set
\[
 \Theta=\theta^1\cdots\theta^{32},\qquad Z_\Omega=\iota_V\Theta.
\]
Then \(Z_\Omega\) is a polynomial of bidegree \((\lambda^7,\theta^9)\). At total momentum zero, \(q=\lambda\partial_\theta=\iota_\lambda\). The Euler vector \(\lambda\) is tangent to the cone. Therefore \(\lambda\wedge V=0\) on the smooth locus, which proves \(qZ_\Omega=0\) as a polynomial identity on the reduced cone. The construction is geometric; it does not identify an arbitrary degree-seven, degree-nine singlet with the top class.

## 2. Regulator evaluation and positivity

Use the standard complex-conjugate contour \(\bar\lambda=\lambda^*\), interpreting the constrained \(r\)'s as \(d\bar\lambda\). The \([d\bar\lambda][dr]\) pair is the Dolbeault top-form integration, as in [Cederwall and Karlsson, Eqs. (2.21)–(2.28)](https://arxiv.org/pdf/1212.5175). The regulator is the actual \(e^{-\xi-r\theta}\), with \(\xi=\lambda\bar\lambda\), and is \(Q\)-closed; signs from the order of odd variables only fix an overall orientation here. For a minimal polynomial the full \(r\) integration takes exactly the term of degree 23 in \(r\theta\), hence gives a linear functional on theta degree nine. At total ghost number seven the minimal \(\lambda\)-degree is exactly seven.

In a local holomorphic chart \(z^1,\ldots,z^{23}\), let \(J_\mu=\partial\lambda/\partial z^\mu\) be the ambient tangent columns and write \(\Omega=F\,dz^1\cdots dz^{23}\), so \(V=F^{-1}J_1\wedge\cdots\wedge J_{23}\). The regulator term supplies the antiholomorphic top coordinate form times the wedge of the 23 theta linear forms with conjugate tangent coefficients. Contracting \(Z_\Omega\) with this theta polynomial gives the ambient Hermitian squared norm of the Plücker coefficients, with a single universal nonzero sign and phase fixed by the chosen orientation and conventions. In particular
\[
 \tau_{\rm reg}(Z_\Omega)
  \ =\ c_0\int_{\mathcal P_{\rm sm}}e^{-\xi}
             \|V\|^2\,i^{23^2}\Omega\wedge\bar\Omega,\qquad c_0\ne0 .
\]
The displayed positive density is the induced Euclidean cone volume up to universal convention factors, since \(\|V\|^2|F|^2=\det(J^*J)\). It is finite and strictly positive with the Gaussian. In particular this generator is detected independently of the choice of the normalization scalar of \(\Omega\). Annihilation of \(q\)-boundaries below shows that its class is nonzero.

## 3. Why the \(q\)-exact contribution has no flux for polynomials

It would be incorrect to assert pointwise that the theta selector annihilates \(q\)-boundaries: it uses **conjugate** tangent coefficients. Use the actual \(Q\)-closed regulator and Stokes' theorem instead, with the finite boundaries controlled as follows.

Let \(X_{\mathrm{proj}}\) be the projectivized pure-spinor cone and \(\widetilde X_{\mathrm{proj}}\) its smooth blowup along the special orbit, as in [Movshev, §§2.2 and 3](https://arxiv.org/html/1105.0127). The total space of the pullback of the tautological line to \(\widetilde X_{\mathrm{proj}}\) is a smooth proper modification of the affine cone. It is an isomorphism over the regular locus. The actual \(\Omega\) pulls back holomorphically across its exceptional sets:
* **Radial zero section.** In a local trivialization with fibre coordinate \(u\), its weight 16 and the projective canonical bundle \(K_{X_{\rm proj}}=\mathcal O(-16)\) give the expression \(u^{15}du\wedge\eta\) up to constant normalization, with \(\eta\) the corresponding local canonical generator on the projective chart. Equivalently the algebraic homogeneous \(\Omega\) and the canonical weight-16 form differ on the smooth cone by a degree-zero unit, extending as a constant by projective normality.
* **Special orbit.** The local transverse model in Movshev's Prop. 9 is the affine Plücker cone over \(\mathrm{Gr}(2,5)\). Its canonical generator has weight five because \(K_{\mathrm{Gr}(2,5)}=\mathcal O(-5)\), as follows from \(T\mathrm{Gr}=\operatorname{Hom}(S,Q)\). Blowing up the transverse vertex is the total \(\mathcal O(-1)\); in its fibre coordinate \(s\) the generator pulls back as \(s^4 ds\wedge\) a regular local base volume. Thus the projective canonical generator \(\eta\) has no pole on the resolution, and vanishes to order four in the transverse exceptional direction. Multiplication by local units and the smooth orbit factors does not alter the absence of a pole.

For a minimal polynomial \(B\) of net momentum zero, \(Q B=qB\) and \(\mathcal N qB=Q(\mathcal N B)\) up to the fixed grading convention. After full theta Berezin integration the \(q\)-differentiation integrates to zero by the odd derivative identity. The remaining top antiholomorphic contribution is \(\bar\partial\) of the degree-22 form in \(\mathcal N B\), paired with the holomorphic \(\Omega\). Its pullback to the proper smooth modification is smooth at all exceptional sets: \(B\) is polynomial, the forms \(r=d\bar\lambda\) pull back smoothly, and \(\Omega\) has the extensions just described. Stokes with a large-radius cutoff now has no inner boundary or singular-locus flux. The only cutoff derivative is on an outer annulus; by homogeneity all polynomial and differential-form factors grow at most polynomially on its compact resolved unit model, while the Gaussian decays exponentially. The error tends to zero. Thus
\[
 \tau_{\rm reg}(qB)=0
\]
on the minimal polynomial domain. The argument uses pullback only to justify integration of the actual regular-locus measure; it is not a replacement of the pure-spinor state space by forms on a resolution. It establishes no boundary conditions for fields or gauge parameters with additional poles.

## 4. Comparison on opposite-momentum cocycles

For minimal polynomial cocycles \(U_{-p},W_p\) of complementary ghost numbers adding to seven, their product with the momenta paired is \(q\)-closed at net momentum zero, by the superspace derivation rule. A \(Q\)-exact change in either representative changes that product by a \(q\)-boundary with the ordinary parity sign. The regulator depends only on its \(\lambda^7\theta^9\) coefficient. The cohomology in that bidegree is the one-dimensional top class, as used in [Cederwall, §2.3](https://arxiv.org/pdf/0912.1814) and in the [sealed minimal cyclic comparison](../../adynkra-11d-source-pairing-degree-gate-20260913.md). Both traces descend to it, and the regulated trace is nonzero by \(Z_\Omega\). Hence
\[
  \tau_{\rm reg}(U_{-p}W_p)=c\,\tau_{\rm min}(U_{-p}W_p),
  \qquad c\ne0 ,
\]
with one \(p\)-independent scalar for the chosen regulator, orientation and minimal trace convention. The same statement holds with the fixed suspension signs on both pairings. This compares only the polynomial cohomological products; there is no implication that the regulated integral agrees with the minimal trace on nonminimal off-shell directions. The absolute value or sign of \(c\) relative to \(\tau_{\rm min}(\Phi(F_9))=-1\) is not fixed here. In particular the \(1/2\) for the transverse normal map is not being used as a numerical normalization of the regulated action.
