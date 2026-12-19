# Hand checks for the local test and paired boxes

For STRICT-DECISION.md, outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

Sol hand checks in chronological order. The second flags a problem; the third checks the repair. These comments do not independently execute the readers or certify the open rows. The following digest binds the final packet, not the earlier drafts. M5-L39-TWIST adds the explicit complementation observation after review.

m5-local.sha256: 24575ecfda85dad2adbe59f6d781c95973da21e81217c6da69e744c844b6d17f

## 01a275e7-96c3-7882-a7fa-2bd4a672aef5 at 2026-12-14T18:56:01.096342+00:00

Turn text SHA-256: 0cf6c45ea6a1f8ac970c180905f508775f463b22d37e429499c759982563f466

**A. A new polynomiality exclusion covers a split nonabelian family in ranks two and three.** Suppose the full SO stabilizer is connected and acts on \(E=\mathbb R^4\oplus\mathbb R^6\) as \(\mathrm{SU}(2)\times S\), with the quaternionic doublet on the four-space and the torus \(S\) acting only on the six-space. The \(\mathrm{SU}(2)\) centre kills odd exterior degrees on the four-space. Thus nonzero \(B\) requires a signed three-axis relation on the six-space. In rank three this gives \(S=\ker(x_1x_2x_3)\) after orienting the planes. In rank two, the second independent relation must come from an equal-speed pair: the even \(A,Z\) weights on the six-space have at most two occupied axes. This forces primitive speeds \((1,1,2)\) up to signs and permutation.

**B. The cube pole survives the nonabelian integral.** Integrate the \(\mathrm{SU}(2)\) variable first. Its two vector planes have the same eigenvalue pair \(z,z^{-1}\). Each Laurent coefficient of \(((1-tz)(1-t/z))^{-2}\) has denominator dividing \((1-t^2)^3\), so this integration is regular at \(t=\zeta_3^{-1}\). On either cube profile all three toral \(y_i=x_i+x_i^{-1}\) equal \(-1\). The symmetric test factor \(e_2(y_1+1,\ldots,y_5+1)\) then becomes \((y+1)^2\) on the \(\mathrm{SU}(2)\) planes, cancelling their denominator at the selected phase.

The sum of the two inverse-profile fibre traces is a real polynomial \(F(y)\) there. It is nonzero at \(y=2\): the connected spectator circle acts on one Clifford block times the identity on its multiplicity space, after absorbing the scalar circle twist into the block. On the spin-centre-even block, divide the trace sum by that multiplicity before reduction modulo \(1-\zeta_3\); the result reduces to twice a power of two. A further symmetric test restricting to \(F(y)\) therefore gives a strictly positive Haar integral of \(F(y)^2(2-y)^2\), up to a common nonzero phase. The toral radial limit has order two for slopes \((1,1,-2)\), and order one for the two-dimensional triangle \(b_1+b_2+b_3=0\). Both local integrals are positive. Other toral crossings have at most one match in the circle case or two independent matches in the triangle case, so they do not contribute at the leading order. This excludes the stated split connected family, not disconnected stabilizers or a circle acting nontrivially on the four-space.

**C. Two-form-only cannot evade the minus-lift.** Once \(i_pZ=0\), \(Z\) lies in \(\Lambda^2E\). The lift of \(-I_E\) fixes it, so it belongs to every such geometric stabilizer. The paired example retains the lift on both factors; it cancels the opposite trace phases by rational exchange instead. That is not an escape from the lift hypothesis, nor does it supply a visible vertex or punctured null wave.

## 01a275ef-0d88-72e3-82a2-7d2b36eb7ff1 at 2026-12-14T19:04:29.747394+00:00

Turn text SHA-256: 647fb4bf7cb2177fa1b9628447712d02bfef66253364a4b3d1be1932fc5d61d4

**A. B1–B3 pass.** The graded degree bound justifies boundedness for each fixed smooth test, not polynomiality for smooth tests. The no-coloop hypothesis gives the required integrable majorant by averaging over bases and applying Hölder. The positive-relation test then gives a strictly positive transverse density. The Clifford congruence also passes: at the central specialization, divide out the common residual dimension and multiplicity before reduction.

**B. B4 has a localization gap as written.** A symmetric bump selects an ambient eigenvalue profile, not an \(H\)-conjugacy class. Knowing that the positive *torsion points* are related by the actual Weyl group and inversion does not by itself identify the nearby lifts of a profile. An ambient signed permutation can fix the torsion point and act nontrivially along its free sheet. The proof must control those lifts before inferring noncancellation.

**C. The gap can be closed for a single \(SU(2)\) derived factor.** Each positive \(SU(2)\) speed has even multiplicity on the real ten-vector: quaternionic types have even complex multiplicity, and a real type of odd multiplicity would give a common torus-fixed vector in its zero-weight space. At least two matched planes are free of the coroot, so exactly two planes move under it. The primitive coroot direction \(a\) therefore has two entries \(\pm1\).

On the sheet through \(h\), any ambient signed permutation preserving that sheet permutes \(h\) and its root reflection \(sh\). Inversion takes the sheet elsewhere because a fixed matching phase is nonreal. If \(sh\ne h\), a permutation fixing \(h\) also fixes \(sh/h\), a nontrivial odd-order point on the coroot circle. Thus it fixes \(a\) modulo that odd order, hence fixes \(a\) exactly since the entries are \(0,\pm1\). So every such profile lift agrees along the path from \(h\) to the central specialization. If \(sh=h\), congruence applies at \(h\) itself. In either case the trace sum has a common nonzero sign near a point on the path; perturb to a regular point away from intersections with distinct sheets before choosing the bump. This repairs the \(SU(2)\) application, but not the general higher-derived-rank statement.

## 01a275f2-0754-7292-8eb8-a14a5811fdfa at 2026-12-14T19:06:01.016223+00:00

Turn text SHA-256: add67fe3aee0d2a5f9736a9349df4f592f4b46cfa8d523f0aaff5637124a5887

**A. `PAIR-BOXES.md`: the positivity transform passes.** Multiplying the \(B_5\) alternant columns by the spin factor gives the stated \(C_5\) expansion. Surviving exponent rows stay in order; collisions and zero rows vanish, so no negative signs enter. The saved reader checks nonnegative multiplicities and reconstructs both full weight maps, restoring the spin factor for \(F_1\). I reviewed the source and receipt without rerunning it.

**B. Full box recovery passes, not just endpoint recovery.** For each fixed test \(f\), the harmonic series has nonnegative integer coefficients before restriction admissibility is assumed. The torus ratio is bounded by \(1/t\) in each plane and tends to one almost everywhere, so the finite radial limit forces only finitely many nonzero coefficients. Only the harmonics restrict with a trivial type, which identifies that sum with the restriction pairing. The final triangular step is valid: the box with upper corner \((b_1,\ldots,b_4,|b_5|)\) contains the desired flip orbit once per member, and every other label has strictly smaller absolute-coordinate sum. This recovers \(\operatorname{Res}V=X\) with \(C=0\) for the specific paired character, not a visible lattice or a null wave.

**C. Revised `M5-LOCAL.md` B4 closes the localization gap in its stated scope.** A signed permutation preserving a sheet germ preserves the full translated subtorus. If it fixes \(m\), it preserves the fixed matching phases, so it sends \(sm\) to another positive torsion point in that same sheet. The orbit hypothesis forces it to fix \(sm\) too. For a noncentral rank-one derived point, fixing \(sm-m\) then fixes the primitive coroot direction exactly: its entries are \(0,\pm1\) and the torsion order is odd. Thus the nearby profile lifts share the nonzero trace sign along the path to the central specialization. Avoiding proper sheet intersections before placing the bump is essential and is now explicit. The central-point case follows directly by continuity. I do not read this as closing noncentral cases of higher derived rank.

## 01a275f5-cbb0-79c2-8470-de270c9e210b at 2026-12-14T19:10:20.236115+00:00

Turn text SHA-256: 533e62532e5bb5e684615a5a58d008727e068b29856798c5207d504d84e16fda

**B3, L33/L46: passes.** Differentiating \(z/(1-2z\cos u+z^2)\) gives the stated doublet expansion. With the local cutoff, the smooth class coefficients decay rapidly and uniformly in the centre angle and radial parameter. The numerator therefore extends to \(z=1\) with value \(A(1)\). This leaves two circle factors with opposite slopes \(2\) and \(-d\); their scaled integral is strictly positive. This handles the vanishing Weyl density without using the unweighted torus pole.

**B4, L61: passes.** I get the same Fourier indices and the same subtracted coefficient \((j-3i)/25\). The uniform tail bound is sufficient for termwise passage to the limit. In angular coordinates the resulting functional is \((\partial_z-3\partial_h)/(25i)\). When \(5\mid D\), the common residual character has a simple zero in the \(h\) direction only. After removing it, the remaining operator on the spin-centre-even space has fifth power one, so the inverse-trace sum is nonzero by congruence without a factor of \(D\). The key point is that the amplitude vanishes at the patch centre for **every** \(\rho\), not merely at \(\rho=1\). Thus the constant subtraction removes no part of the derivative pole.

**L14: the scoped argument passes.** A three-cycle contributes either three primitive ninth-root planes or an eigenvalue one, neither compatible with the target profile. Near the chosen point the free pair stays spectrally distinct from the cube triple, so the four sign lifts are the complete local sum. At free angle zero, component conjugation takes the cube element to itself or its inverse, making the normalized inverse-trace sum common across connected types. This covers the torus or first-block \(A_1\) case only, not a root on the last three planes.

## 01a275fb-4323-7202-863a-b40e399f53fa at 2026-12-14T19:16:12.912777+00:00

Turn text SHA-256: 0061b3d5be5ef72d56db9c5842bcd004d680e89c5adb378d854a8d88aac32978

**All-phase bound: passes at full bracket rank.** Nonparallel slopes give the required dichotomy at a nonreal phase: an open half-plane gives uniform Fourier decay; otherwise a positive triple gives a nonzero augmented determinant of absolute value at most \(3\cdot4=12\). At \(-1\), two matching planes give an order bound of \(2|\det|\le8\), and the factor \(1+t\) controls a single matching plane. The stated vanishing orders leave at worst logarithmic radial growth, which cannot be a pole of the rational series. For spinorial tests the lift average includes the test character on each lift; the same minimum-order bound still applies.

**Twist support: passes.** With \(K=0\), a zero constant term forces the whole nonnegative harmonic series to vanish. The first-order Poisson limit then kills all five single-wall contributions, using the nonnegative Fourier coefficients of \(G\). The second-order remainder has a positive weak limit supported on the pair kernels, with mass at least \(1/4\) at the identity and total mass at most \(10/4\). The identity contribution \(32768/4\) dominates the worst possible off-identity contribution \(8(10/4)\), independently of the twist. Thus \(-\mu\) must occur in \(F\). Complementing the sixteen letters preserves parity and negates the weight, so the prefix check correctly uses \(F_\mu=F_{-\mu}\).

The saved degree-22 check leaves eleven **necessary** signed labels. It does not establish termination at degree 22, full-box positivity, or a visible lattice. Nothing was rerun.
