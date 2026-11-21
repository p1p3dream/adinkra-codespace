# Mixed spinor/vector-spinor P04 cross-channel gate

This is a bounded gauge-compatible correction for one old-boson-to-auxiliary
cross-channel, but the metric coupling is **a duplicate of the archived old
gravitino map modulo gauge**, not a new irreducibility mechanism. It does not
close the remaining auxiliary, old-boson, or new-fermion anticommutators.

## Complete small operator space

Let (W=S_{32}\oplus W_{320}), where (W_{320}=\ker t\) in
\(V\otimes S\), (t(\psi)=\sum_u\Gamma_u\psi_u\). The exact projector is
\(P_{320}=1-jt/11\), (j_u(\chi)=\eta_u\Gamma_u\chi\).
The degree-one Lorentz-equivariant maps from the old metric boson to (W)
have five channels: three to (W_{320}), two to (S_{32}). Their exact
Clebsch formulas and full/held-out covariance checks are in
`results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion320_six_clebsch.json`
(SHA-256 `381d1c7f64e6b52a989b8da109145dfb6ff5b286ee7ed42be5109092f2fcf061`)
and the independent B5 inventory. The threeform-to-(W_{320}) space has
three further channels, but none is used here.

The unique constant return from either (W_{320}) or (S_{32}) to the
form11-X0 auxiliary copy is normalized as (X_0|_{W_{320}}) and
\(Z_\beta(\chi)_a=(C\Gamma_a)_{\beta s}\chi_s=X_{0,\beta}(j\chi)_a\).
At (p=e_0), rows of the necessary transverse gauge condition on the
five source coefficients have rank three. Three independent rows are

\[
\begin{pmatrix}
-1&-1&-1&11&11\\
10&0&11&0&11\\
-1&0&0&0&11
\end{pmatrix}.
\]

The first three columns include the factor (11P_{320}); the last two
are multiplied by 11 for the same denominator. The old metric class
\(h_{1,10}\) has cross row ((0,0,-11,0,0)\), independent of these gauge
rows. The rational coefficient vector

\[
(1/2,\ 1/2,\ -1/2,\ 0,\ 1/22)
\]

annihilates all 112,640 transverse gauge cells for all (h_{0u}), all
source and return charges, and all ten transverse target coordinates.
Its one ordered product on (h_{1,10}) is (+1/2); at charge pair
((0,0)), the two equal orders total (+1), canceling the archived
(-1) defect in this form11-X0 coordinate. This is not a complete
old-boson-to-A cancellation in the other nine auxiliary copies.
The exact receipt is
`results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion32_320_mixed_gauge.json`
(SHA-256 `3e4692c557f29be5d12911da0b728cf181ebb297ee158621f94829a73a3a698c`).
Its independent all-cell audit is
`new_fermion32_320_mixed_independent_audit.json` in the same directory
(SHA-256 `cbd88fcee80801389fa2e8ace8d6f2c0a980747d0471d2523b1270c73157e99a`).

## Full gauge image for this channel

The 352 nonzero residual cells lie only in the longitudinal (e_0)
coordinate of the form11-X0 copy. Exact contraction of the joint auxiliary
gauge generators with the invariant charge matrix gives

\[
\frac1{32}\sum_{\beta,\epsilon=1}^{32}
C_{\beta\epsilon}X_\beta K_\psi(e_0)\epsilon
=-e_0\quad\text{in form11-X0},
\]

with **zero** in the scalar, other form copies, and all three hooks.
The producer evaluated 44,000 source-coordinate terms; the independent
audit checked the Clifford trace and hook projector identities.
Producer receipt:
`results/direct_splitting_p04_aux_mixed_h3_20261031/aux_c_mode_gauge_lift.json`
(SHA-256 `4cdbeb0473ac8bd62ed49783bfa4f787eff0019b36e9eb11790f647ed20f2d2b`).
Independent audit:
`results/direct_splitting_p04_aux_mixed_h3_20261031/aux_c_mode_independent_audit.json`
(SHA-256 `4bbe7f4e09e2d5b6f2f31998409607975b8b7ba5db9e845cac9c771313cfafca`).
Therefore the entire displayed (W\to A\) image of the old metric gauge
lies in the **full** joint (K_A) at (e_0), not merely in a transverse
coordinate kernel.

There is also a compatible new-fermion gauge graph. Under the diagonal
embedding
\(\iota:W_{320}\oplus S_{32}\to V\otimes S\),
\(\iota(w,\chi)=w+j\chi\), the chosen old-metric-to-(W) map sends every
nonnull reference diffeomorphism gauge vector into the old (K_\psi(e_0)).
An exact check covers 123,904 embedded cells: zero transverse, 352
longitudinal. The (h_{00}) charge-to-spinor block is (-11I_{32}) after
the receipt's factor 22, so the induced (K_W) has rank 32. The archived
old (BF) map annihilates (K_\psi(e_0)) in all 179,200 old-boson
gauge-quotient cells. Thus choosing (W\to B_{\rm old}=BF\circ\iota)
preserves this (K_W) modulo old boson gauge at (e_0).
Receipt:
`results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion32_320_gauge_graph.json`
(SHA-256 `d4fcbfb3b6ecdb99f18300de0d0311afe8e847beee906376923534d4e9248594`).
Independent replay:
`new_fermion32_320_gauge_graph_independent_audit.json` in the same directory
(SHA-256 `038ed2f0ad000f4ee34ae5e814b3cf42db61995bf40be7fe9bebd38b8abffadc`).

This verifies the displayed **metric-gauge-to-(W)-to-form11 and
metric-gauge-to-(W)-to-old-boson** paths at the reference momentum.
The threeform source map is set to zero in this bounded test. No new
fermion-to-other-auxiliary map, auxiliary-to-(W) map, reverse cross
cancellation, (A\to A) rank, or full (Q^2) closure is asserted.

## Redundancy check

Under the diagonal embedding \(\iota:W_{320}\oplus S_{32}\simeq F_{\rm old}\),
the displayed metric-source map satisfies the exact identity

\[
\iota U_{\rm mixed}(p,h,\epsilon)
=-FB_{\rm old}(p,h,\epsilon)
+\tfrac12 p\otimes(\operatorname{tr}_\eta h)\epsilon.
\]

The last term is in the old gravitino gauge image. A direct check covers
all 11 momentum coordinate axes, 66 metric basis inputs, 32 charges and
352 vector-spinor coordinates, **8,177,664 exact cells**, with no mismatch.
Because both maps are linear in momentum, this proves the polynomial
identity for every momentum. Its producer receipt is
`results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion32_320_duplicate_identity.json`
(SHA-256 `1b39eec69bef2ce98046662d3a407abfba2bc853345e2f9fd6c900eea01dc85f`).
An independent replay checked complete (e_0) and (e_2) slices. This
explains the successful gauge graph and cross-cell cancellation: on the
metric quotient, the new map is simply the negative old (FB) map.
Independent receipt:
`results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion32_320_metric_redundancy_independent_audit.json`
(SHA-256 `b3c63b3673572636f258644e56508473dbd681041411c8301baff3f245961029`).

This identity does **not** prove a full contractible summand. The chosen
new (W) has no threeform source map, whereas the archived old (FB)
has a nonzero transverse response on the nongauge threeform (A_{123})
at (p=e_0): its `six_FB` cell at charge 0, output ((v,s)=(1,16))
is (-2). The metric source has copy-space direction ((1,-1)) modulo
gauge, while that threeform source has direction ((1,0)). These are
independent, so no constant change of the two fermion-copy coordinates
annihilates both source couplings. Auxiliary and return blocks still need
a full splitting test. The metric cross repair itself should not be
counted as new progress toward irreducibility.

An explicit invertible source-level copy change makes the boundary clear.
Identify (W\) with (F_{\rm old}\) by \(\iota\) and set
\[
\begin{pmatrix}\Phi\\\Xi\end{pmatrix}
=\begin{pmatrix}1&1\\1&0\end{pmatrix}
\begin{pmatrix}\psi\\\iota W\end{pmatrix},
\qquad\det=-1.
\]
On the metric source,
\(Qh\mapsto(\frac12p\otimes\operatorname{tr}_\eta h\,\epsilon,
FB_{\rm old}h)\): \(\Phi\) receives only old-fermion gauge and
\(\Xi\) receives the archived map. On the threeform source,
\(Q A_3\mapsto(FB_{\rm old}A_3,FB_{\rm old}A_3)\), which is nonzero in
both new coordinates. This is a basis-change witness for **metric-source
redundancy only**, not an idempotent or a chain-homotopy decomposition of
the incomplete supercharge complex.

## Size boundary

Adding the gamma-traceless twoform-spinor (1408) would make the raw new
fermion sector (32+320+1408=1760). The displayed 32-dimensional (K_W)
leaves 1728 new fermionic quotient classes, thirteen above the conditional
(A\to A) injection gap of 1715. The total bosonic quotient still exceeds
the old-plus-new fermionic quotient by 162, and strict full-32 Clifford
divisibility is a much stronger requirement. The 1408 has not been given
operators or a gauge graph here.
