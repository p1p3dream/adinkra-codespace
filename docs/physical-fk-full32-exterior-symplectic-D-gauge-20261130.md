# A symplectic covariant-derivative gauge changes the null module but fails the spectrum

30 November 2026.

A new Lorentz-polynomial gauge map on the globally closing exterior fields gives a **nonzero, constant-rank field quotient** at both nonnull and nonzero null momentum. Its actual null radical module is not a regular exterior module. There is an explicit polynomial kinetic with no nonnull Euler modes, but **every** paired invariant kinetic on this gauge quotient has at least \(23{,}178{,}608{,}640\) null Euler modes per parity. Therefore this candidate cannot retain just the ordinary physical \(128\mid128\) modes. The obstruction does not assume a choice of old-action pullback.

## Actual changed gauge

Keep \(V=\Lambda C_{\rm ch}^{\vee}\otimes H\) with the literal inherited ordinary tensor gauge \(G_0\) and the full exterior action \(Q_x=\iota_x+\varepsilon(\kappa_p(x,-))\). Write \(C\) for the authenticated alternating charge pairing, \(\slashed p=C^{-1}\kappa_p\), and \(q=p^2\). Define \(D_x=\iota_x-\varepsilon(\kappa_p(x,-))\) as in the [original exterior construction](physical-fk-full32-exterior-tensor-dilation-20261129.md). Use a second copy of \(V\) as the even gauge parameter module for the map
\[
 L(p)=\tfrac12\sum_{a,b}(C^{-1})_{ab}\,D_{e_a}(p)D_{e_b}(p),\qquad
 G_{\rm new}=G_0+\operatorname{im}L .
\]
The notation uses a charge basis \(e_a\), with the inverse pairing specifying the invariant bivector. The degree is at most two in momentum. The two \(D\) factors anticommute with each \(Q\), so \(L\) commutes with all the \(Q\)'s and preserves inherited gauge, including its ordinary relations. The gauge is the image of these actual columns, not a pointwise enlargement of some localized kernel.

At \(q\ne0\) take the two opposite slash eigenspaces with eigenvalues \(\pm\lambda\), \(\lambda^2=q\). They are Lagrangian for \(C\), of dimension 16 each, and have dual symplectic bases. Since \(C(e_i,f_j)=\delta_{ij}\), the \(D\) anticommutator in a paired channel is \(2\lambda\). With \(N_i=D_{e_i}D_{f_i}/(2\lambda)\), the \(N_i\) are commuting occupation idempotents on the right Clifford factor. The operator is \(L=\lambda(16-2\sum_iN_i)\). The full exterior space is the regular Clifford module at nonnull momentum, with a left action by \(Q\) and a graded right action by \(D\). The zero eigenvalue on the right factor has dimension \(\binom{16}{8}\); its multiplicity from the left factor is \(2^{16}\). Hence the field quotient modulo \(\operatorname{im}L\) retains this nonzero sector. This is a rank proof using a complex fibre basis, not a definition with inverse momentum.

## The actual null image and the radical top and socle

At nonzero null \(p\), the radical \(N\) is Lagrangian for \(C\): it equals \(\operatorname{im}\slashed p\), and \(C(\slashed p u,\slashed p v)=-C(u,\slashed p^2v)=0\). Choose a symplectic dual active complement with an orthonormal complex basis for the active charge form. Then \(L=\sum_i L_i\), with \(L_i=-D_{e_i}D_{f_i}\) and \(D_{f_i}=\iota_{f_i}\). The \(L_i\) commute and have square zero. On the full exterior factor the algebra of the \(L_i\)'s acts as
\[
 B=\mathbb C[x_1,\ldots,x_{16}]/(x_i^2),\qquad x_i\longmapsto L_i .
\]
It acts freely: apply a product \(\prod_{i\in I}L_i\) to any active-exterior vector tensored with the top radical form. It removes precisely the radical occupations \(I\) and acts invertibly on the active factor. These vectors are a basis over all \(I\). The actual new specialized quotient therefore replaces \(B\) by \(B/\ell B\), where \(\ell=\sum_i x_i\).

In Boolean degree \(r\), multiplication by \(\ell\) is the inclusion operator adding one occupied slot. Its transpose removes one, and their commutator on degree \(r\) is \(16-2r\) in the order removal followed by addition minus the reverse. The resulting norm identity gives injectivity below the middle; occupation complement gives surjectivity above it. Thus \(B/\ell B\) has dimensions \(\binom{16}{r}-\binom{16}{r-1}\) in degrees \(0\) through \(8\), zero above, and total \(\binom{16}{8}=12{,}870\). Its top Boolean degree has dimension \(1{,}430\). This agrees with the generic quotient dimension, so the changed actual gauge has constant rank through the punctured null shell. After the inherited \(495\)-dimensional old gauge quotient is included, the actual added gauge has **\(854{,}250{,}946{,}560\)** directions per parity and the remaining field quotient has **\(208{,}753{,}459{,}200\)** per parity.

Each radical charge commutes with \(B\). On an active vector tensored with the top radical form, \(Q_{f_i}\) equals \(x_i\) applied to another vector in the same top generating space by an invertible active operation: \(Q_{f_i}=D_{f_i}\), and \(D_{e_i}\) is invertible there. Therefore the radical images sum to the positive Boolean ideal times the quotient, and all vectors in its last Boolean degree are in the radical socle. Extracting the \(256\)-dimensional active Clifford matrix factor leaves \(m=126{,}720\) copies in the degree-zero generating space. The radical top has dimension \(m\), while the radical socle has dimension at least \(1{,}430m\). Multiplication by active chirality in the Morita reduction does not change either dimension.

For any even paired Ward kinetic, the null source and opposite target are the actual quotient at \(p\) and the graded dual of the actual quotient at \(-p\); the latter is equivalently the annihilator of the actual gauge there. The Ward identity makes the kinetic an intertwiner with this dual action. The radical socle of the target has dimension \(m\), the top dimension of the opposite source. Since the image of the source socle must lie there, the reduced kinetic kernel has dimension at least \((1{,}430-1)m\). Restoring the active factor and using its odd invertible charge to pair parities gives the claimed \(23{,}178{,}608{,}640\) modes per parity. This argument excludes one physical active simple even before testing a literal old kinetic or old mode map.

## An explicit action with no extra nonnull modes

For a useful control, take the even polynomial
\[
 P(L,q)=\prod_{j=1}^{8}(L^2-4j^2q).
\]
It annihilates \(\operatorname{im}L\), by the nonnull diagonalization and polynomial continuation, and is invertible on the surviving zero eigenspace at \(q\ne0\). The formal Berezin adjoint across opposite momenta reverses two odd \(D\) factors with a minus sign; their antisymmetric contraction gives \(L\) even self-adjoint. Consequently the tensor Berezin/old kinetic with \(P\) inserted is a formally paired polynomial Ward kinetic, gauge-null on both inherited and new actual generators. It has no nonnull Euler modes because the old quotient kinetic is nonsingular there. No polynomial projector using inverse \(q\) was used.

At null \(P=L^{16}\), of rank \(2^{16}\) on the exterior space since it fills exactly the top Boolean degree before quotienting the target via the dual. Combined with the literal old null kinetic ranks \(47,192\), this gives \(7{,}831{,}552\) kinetic rank per parity and **\(208{,}745{,}627{,}648\)** Euler modes per parity on the changed gauge quotient. Thus the explicit nonnull control is not a physical action. The more general socle obstruction shows that replacing only its coefficients cannot cure the mismatch.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-exterior-symplectic-D-gauge-exact.json) and [checker](../scripts/fk/seal_component_full32_symplectic_D_gauge.py) bind the authenticated old ranks and verify the paired signs, gauge descent, polynomial annihilator, and constant gauge rank in a four-charge control. The full-rank claims use the factorized arguments above. They do not apply to arbitrary changed exterior gauges or nonpolynomial field equations.
