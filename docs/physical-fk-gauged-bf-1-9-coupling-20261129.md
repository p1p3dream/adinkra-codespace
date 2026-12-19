# A 1/9-form BF pair supplies a partial gravitino Euler correction

29 November 2026. This is a positive action-and-gauge coupling control, not strict closure. It follows the [negative 3/7-form test](physical-fk-gauged-bf-3-7-first-gate-20261129.md).

## The auxiliary module

Work over \(\mathbb R[p_0,\ldots,p_{10}]\). Add even fields \(b\in V^*\) and \(c\in\Lambda^9 V^*\) with independent gauges \(b\mapsto b+p\beta\) and \(c\mapsto c+p\wedge\gamma_8\). The second gauge has the successive wedge reducibilities down to scalars. Use the volume dual to write \(c\) as a bivector \(\widehat c\in\Lambda^2 V\), and write \(D(p)\widehat c=\iota_p \widehat c\). The even Hessian is the formally self-adjoint first-order symbol
\[
 H(p)=\begin{pmatrix}0&D(p)\\-D(p)^{\mathsf T}&0\end{pmatrix}.
\]
Keep the authenticated old action, ordinary old gauge and old supersymmetry blocks fixed; there is no old/BF kinetic mixing in this test.

For every \(p\ne0\), the two field quotients both have dimension 10. The BF kinetic pairs them nondegenerately, as follows either from the wedge pairing on any complement to the line \(\mathbb Rp\), or from \(\ker D(p)\) being exactly the nine-form gauge. This holds at nonzero null \(p\) as well. There are no added local propagating modes, and there is no assertion on global zero modes. At \(p=0\) all the auxiliary kinetic and gauge symbols vanish, so the module is not a free nondegenerate constant auxiliary sector.

## An exact nonzero mixed action and gauge control

Use the old gravitino space \(F=V^*\otimes S\), ordinary gauge \(G_\psi(\epsilon)=p\otimes\epsilon\), and authenticated Euler symbol \(E(p)=\sum_i p_i E_i\). Fix one spinor \(s\ne0\). This numerical control uses the coordinate identification \(V\to V^*\) that maps each chosen vector basis element to its dual covector. Products \(PD\) and \(-P^{\mathsf T}E\) use this identification; it is not a Lorentz metric or a covariant identification. Define, in those coordinates,
\[
 P(b)=b\otimes s,\quad L=(P,\ P D),\qquad
 M=\binom{-P^{\mathsf T}E}{Z},
 \qquad D(p)Z=-P^{\mathsf T}E(p).
\]
Here \(Z:F\to\Lambda^2 V\) is a constant map. To construct it, write \(W_i=-P^{\mathsf T}E_i\) and, for \(i<j\), set the \((i,j)\) coefficient of \(Z\) to the \(j\)-th row of \(W_i\). Since \(P(p)=p\otimes s\) and \(E(p)\) annihilates actual old gauge, \(p^{\mathsf T}\sum_i p_i W_i=0\). The diagonal rows vanish and the off-diagonal rows are antisymmetric, so this constant \(Z\) satisfies the stated \(D(p)Z\) identity. No division by momentum is used.

With \(T^\dagger(p)=T(-p)^{\mathsf T}\), the equations give \(H M=-L^\dagger E\) in both auxiliary blocks. The vector gauge is carried to \(G_\psi(s)\) by \(P\); the nine-form gauge is killed by \(PD\). The first component of \(M\) annihilates the old gauge; the second maps it into the polynomial nine-form gauge since \(D(p)Z G_\psi=0\) and the exterior gauge is saturated. Thus these typed arrows preserve the actual direct-sum gauge. Their old-fermion insertion is
\[
 L M=-2P P^{\mathsf T}E.
\]
Unlike the 3/7-form pair, this is nonzero at momentum degree one on the actual old quotient. The diagonal one-charge anticommutator insertion is \(2LM\), of exact quotient rank 10 at \(p=e_0\). This does not cancel the archived Euler defect or solve mixed or AA closure. No full charge-covariance assertion is made for the chosen spinor control.

## Why one pair cannot supply the full defect

Consider \(m\) copies of the even BF pair, with their direct-sum BF kinetic and actual independent gauges, and allow arbitrary regular action-compatible return/source maps. Fix one real coordinate charge and restrict to the actual \(e_0\) quotients along \(p=t e_0\), by projecting to the fixed timelike quotient and then taking coefficients in \(t\). Let \(L_0,L_1\) denote the resulting two lowest return coefficients. The nine-form part of \(L_0\) vanishes: each nine-form coordinate belongs to the auxiliary gauge along multiple coordinate axes, and the corresponding old spinor gauge slots are disjoint. The vector field has quotient dimension 10 per copy, so \(\operatorname{rank}L_0\le10m\).

On these quotients \(H(t e_0)=t H_*\) and \(E(t e_0)=t E_*\), with \(H_*\) skew and invertible and \(E_*\) symmetric and invertible. Comparing polynomial action coefficients gives
\[
 L(t)M(t)=-L(t)H_*^{-1}L(-t)^{\mathsf T}E_*.
\]
After removing \(E_*\), the degree-one coefficient is, up to an overall sign, the symmetric form
\[
 S=L_1H_*^{-1}L_0^{\mathsf T}-L_0H_*^{-1}L_1^{\mathsf T}.
\]
It restricts to zero on \(\ker L_0^{\mathsf T}\); thus each of its positive and negative indices is at most \(\operatorname{rank}L_0\). This uses no bound on higher derivatives. The actual \(320\)-dimensional quotient restriction of every archived diagonal \(J9_{aa}\) has exact inertia \((31,114,175)\). Since the strict diagonal cancellation would require \(S\) to equal \(J9_{aa}/108\) on the quotient, at least **12 active 1/9 copies** are necessary for these pairs alone to supply that Euler correction. This is a lower bound, not attainability. A sector made only of these even pairs cannot satisfy total even/odd parity equality for the full theory, and adding spectators does not demonstrate compatible closure.

### With Lorentz covariance, arbitrary multiplicity of trivial carriers fails

Take the real carrier to be a direct sum of trivial representations. On a given copy, constant gauge preservation applied on each coordinate axis fixes \(P(e_i)=e_i\otimes s_i\). Applying it at \(p=e_i+e_j\) forces \(s_i=s_j\). Thus the full constant space consists of the vector identity tensored with a map from the charge spinor to the old spinor, one such map per copy. With Lorentz covariance the latter intertwiner space has dimension at most one. For a direct proof, use ten boost matrices \(\Gamma^0\Gamma^i\) on the real 32-dimensional spinor. They anticommute and are invertible with scalar squares. Their \(2^{10}\) ordered products are linearly independent: the product for each nonempty index set is conjugate to its negative by an included generator when the set has even size, and by an omitted generator when it has odd size. It is traceless. The trace pairing of any two distinct products is therefore zero, and the trace of each product squared is nonzero. These 1,024 products span the matrix algebra, so the commutant is just the real scalars. The same holds for the dual spinor. If a nonzero intertwiner from the charge representation (spinor or its dual) exists, it is an isomorphism by irreducibility, and any other one is proportional to it.

Consequently, at any fixed charge, all copies share a single spinor line for \(L_0\), so \(\operatorname{rank}L_0\le10\), irrespective of multiplicity. Even giving \(L_1\) the entire unconstrained linear space does not help: the first term in \(S\) has rank at most \(\operatorname{rank}L_0\) by factoring through \(L_0^{\mathsf T}\), and the second by landing in \(\operatorname{im}L_0\). The **combined** degree-one return-image bound for the anticommutator is therefore 20 (with each signature index at most 10), below the required rank 145. This upper bound covers all equivariant first jets without needing to enumerate the smaller allowed \(L_1\) subspace. Arbitrarily many trivial-carrier pairs are excluded as the sole Euler bridge in this class. Nontrivial carriers are not covered.

The [exact test](../scripts/fk/seal_component_bf_1_9_coupling.py) binds the old payloads, reconstructs the constant \(Z\), checks the polynomial cross and gauge identities, tests a changed source entry, and checks all 32 restricted inertias and the rank-10 witness. [Receipt](../results/component_euler_action_signature_20261129/bf-1-9-coupling-exact.json). This is a concrete nonzero Euler contribution from an origin-singular gauged module, not an auxiliary completion and not a result about frozen physical F/K.
