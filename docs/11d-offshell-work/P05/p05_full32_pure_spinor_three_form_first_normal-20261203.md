# First normal pure-spinor map on one transverse three-form

**Result.** For the unit transverse polarization \(A_{234}=1\) on the pinned unramified trait, the minimal pure-spinor first normal map sends the physical ghost-three class to **one half of the transported unit \(A_{234}\) equation class** in ghost four. This is a nonzero class, not just a nonzero representative or a kinetic pairing evaluated before quotienting by gauge. The coefficient is in the archived component coordinates and their fixed polynomial comparison. It is not a normalization of the regulated pure-spinor trace or BV pairing.

## 1. Literal component input, equation and detector

Use the signed archive trait
\[
 k=\tfrac12(e_0-e_1),\qquad \ell=\tfrac12(e_0+e_1),\qquad
 p(\delta)=k+\delta\ell,\qquad p^2=-\delta.
\]
Write \(C_2\to C_3\to C_4\to C_5\) for the relevant gauge, field, equation and Noether portion of the full ordinary complex, with differential \(d=(\ldots,G,E,G^\top,\ldots)\) in its ordinary coefficient coordinates. Let \(v\in C_3\) have just the unit increasing spatial triple \(234\). Let \(a^\#\in C_4\) be the corresponding unit equation row. Indices here are the literal \(0,\ldots,10\) frame indices.

The [ordinary unramified kinetic calculation](p05_full32_ordinary_unramified_smith-20261203.md) authenticates the \(\mathrm{EQSUSYP1}\) source. A bounded read of just row and column \(147\) in the bosonic concatenation (0-based, 66 metric coordinates first) gives the following raw data. Entries displayed are the only nonzero entries in that row and column for the three momentum monomials used on this trait.

| Raw \(K_B\) monomial | Diagonal entry for \(234\) |
|---|---:|
| \(p_0^2\) | \(-1\) |
| \(p_0p_1\) | \(0\) |
| \(p_1^2\) | \(+1\) |

Archive SHA-256: \(478137027af1a25e2582b7519317a6786700c3f84e45b12c4f3385320bd14b3e\). This read did not recompute elementary factors or run the old certificates. The [ordinary equation-coordinate join](../../adynkra-11d-linear-equation-bridge-20260912.md) fixes the form block of \(E\) to \(-\tfrac12 K_B\) in the same basis. Therefore on this one column the exact polynomial is
\[
 d(p(\delta))v=E(p(\delta))v
   =-\tfrac12(-p_0^2+p_1^2)\,a^\#
   =\tfrac{\delta}{2}a^\# .
\]
No mixed or order-two coefficient is present. This also follows from the Maxwell symbol because the fixed transverse triple contracts to zero with both \(k\) and \(\ell\).

The actual two-form gauge sends \(\Lambda\) to \(p\wedge\Lambda\). It has no \(234\) coordinate anywhere on this trait, including after its reducibility is taken into account. Thus \(v\) is a nonzero class in \(\ker E(k)/\operatorname{im}G(k)\). The unit row \(a^\#\) is in \(\ker G(k)^\top\); it is not in \(\operatorname{im}E(k)\), because the \(234\) row of \(E(k)\) is zero. Equivalently the linear functional reading coordinate \(234\) on \(C_4\) is a normalized detector of its degree-four component class and annihilates every Euler coboundary. These are distinct tests on different complex positions.

## 2. Genuine minimal representatives by the finite polynomial comparison

Use the [finite Koszul comparison circuit](../../adynkra-11d-finite-koszul-comparison-20260913.md), with its certified curved lift and exact zero-momentum resolution premise. In its notation \(i\) includes a component into the intermediate polynomial complex, \(h=(\theta\,\partial_\lambda)/N\) on positive total \(\lambda,\theta\) degree, and \(\epsilon\) projects to the scalar component and reduces modulo the eleven pure-spinor quadrics. If \(t(p)=\lambda C\Gamma^v\theta\,p_v\), then the pinned minimal differential is \(Q_p=k_\lambda-t(p)\), where \(k_\lambda=\lambda\,\partial_\theta\); this \(k_\lambda\) is not the fixed null covector. Put \(V(p)=D(\lambda,p)-d(p)-t(p)\). The precise polynomial map is
\[
 \Phi(p)=\epsilon\sum_{j=0}^{32}(-hV(p))^j i,\qquad
 Q_p\Phi(p)=\Phi(p)d(p).
\]
For the present polarization take
\[
 X(\delta)=\Phi(p(\delta))v,\qquad Z(\delta)=\Phi(p(\delta))a^\# .
\]
These are finite circuit representatives with fixed coefficients and no division by momentum. The archived homotopy bounds are the theta-raising bound on the displayed inclusion and the independent resolution-index bound on the augmentation comparison. Both polynomial perturbation arguments apply after specialization at \(k\), or modulo \(\delta^2\); a generic-rank statement alone would not justify this. Consequently \([X(0)]\in H^3(Q_k)\) and \([Z(0)]\in H^4(Q_k)\) are nonzero. The comparison supplies polynomial circuits for both, not a newly expanded 11D coefficient table.

A pure-spinor detector **on cohomology** is obtained by using the inverse of the specialized cohomology isomorphism \(\Phi(k)_*\) and then applying the \(234\) equation-coordinate functional from Section 1. It sends \([Z(0)]\) to 1 and kills \(Q_k\)-exact equation representatives. This detector does not assume that the regulated integral with a chosen opposite wave realizes the inverse map or this coefficient.

## 3. The first normal map and what is normalized

The exact lifted chain identity on this column reads
\[
 Q_{p(\delta)}X(\delta)=\tfrac{\delta}{2} Z(\delta).
\]
In particular the derivative calculation can be performed before choosing any detector in the regulated source space:
\[
 Q'_0X(0)=\tfrac12 Z(0)-Q_k X'(0),\qquad
 Q'_0=-\lambda C\Gamma^v\theta\,\ell_v.
\]
The coefficient of \(\delta\) in \(Q_{p(\delta)}^2=0\) is the anticommutator \(Q_k Q'_0+Q'_0 Q_k=0\). It proves the first normal map is well-defined on \(H^3\) into \(H^4\) and that replacing a field representative by a \(Q_k\)-coboundary alters the result by an equation coboundary. Changing a first-order lift of \(X(0)\) adds only a \(Q_k\) boundary as well. Thus the first normal map is
\[
 [X(0)]\ \longmapsto\ [Q'_0X(0)]=\tfrac12[Z(0)]\ne0.
\]
This is the one transverse ordinary simple zero transported by a chain map valid on the actual normal base. It is not a comparison of a minimal trace kernel with the gauge image. A separately normalized cyclic comparison is still required to identify this detector with a chosen **opposite-momentum** BV functional, or to quote an absolute regulated pairing coefficient; the finite Koszul comparison explicitly leaves that open. No assertion about all 256 modes, extra nonminimal directions, or an ordinary off-shell parent follows from this test.
