# A source-descending 1408 channel in the bounded P04 auxiliary module

The displayed ten-copy bosonic auxiliary module \(A\) contains one
dual hook429 summand. Let \(W_{1408}=\ker(\tau:\Lambda^2V\otimes S\to
V\otimes S)\), with the exact gamma-trace projector used in the typed
1408 screen. Three Lorentz-equivariant, momentum-linear maps from this
hook429 summand to \(W_{1408}\) are

\[
\begin{aligned}
H_1^{ab}&=P_{1408}\bigl(p^iH_i{}^{ab}\epsilon\bigr),\\
H_2^{ab}&=P_{1408}\bigl(H_i{}^{ab}\Gamma^i\Gamma(p)\epsilon\bigr),\\
H_3^{ab}&=P_{1408}\bigl(p^{[a}H^{b]}{}_{cd}\Gamma^c\Gamma^d\epsilon\bigr).
\end{aligned}
\]

The brackets in \(H_3\) denote unnormalized antisymmetrization. The dual
hook slots are raised by the Lorentz metric before the primal
twoform-spinor projector. All three raw tensors pass 55 Lorentz generators
on three independent ambient inputs, 495 exact Lie checks. Omitting the
dual metric fails a boost check. Their exact projected-output minor is
\(920/243\); since the B5 character calculation gives
\(\dim\operatorname{Hom}(V\otimes429\otimes S,W_{1408})=3\), they form a
complete source Clebsch basis for this **one hook429 summand**.

The combination

\[
U=H_1-H_2+H_3
\]

annihilates the entire displayed joint auxiliary gauge image
\(K_A(p)=\operatorname{span}_{\beta,\epsilon}
X_\beta K_\psi(p)\epsilon\). At \(p=e_0\), the exact test covered all
32 new charges, 32 old supercharge labels, and 32 old gauge spinors:
32,768 source inputs, with zero residual in every \(W_{1408}\)
coordinate. Changing the sign of \(H_3\) is detected. The hook image
alone suffices because \(U\) is zero on all other auxiliary summands.

The maps and the archived \(X,K_\psi\) are Lorentz-equivariant and
polynomial in momentum. Covariance extends the zero identity from
\(e_0\) to the timelike nonnull orbit; homogeneity extends it to an open
timelike cone. A polynomial zero on that open set is identically zero,
including at null momentum. Thus \(U\) is a globally polynomial map
\(A/K_A\to W_{1408}\) for this **displayed gauge presentation**.

This is not the zero map. For the pure hook tensor obtained by taking
the auxiliary-spinor coefficient \(\beta=0\) of the projected
\(H(i,a,b,v=1,s=0)\), the source quotient functional
\(\lambda_{1,10}=H_{429}(0;1,10)-20F_{165,X0}(0,1,10)\) is 10.
The image \(U(h)\) has 18 nonzero \(W_{1408}\) coordinates, including
\(W^{0,4}_{8}=-10/3\). The displayed constant return map to the
hook429 summand gives \(\lambda_{1,10}(YU(h))=-800\). The functional
annihilates every \(K_A(e_0)\) generator. Consequently \(YU\) is a
nonzero endomorphism of the auxiliary quotient at this momentum.

This does **not** establish new off-shell closure or a rank increment
beyond the old-fermion path. The other Q blocks, any \(W\) gauge graph,
and the full \(A/K_A\to A/K_A\) rank relative to the old320 path remain
open. In particular no irreducibility conclusion follows.


## A distinct charge-indexed Spin10 channel

At \(p=e_0\), the spatial twoform-spinor projector is
\[
P_{560+560}=I-\tfrac18i\tau_{10}
  +\tfrac1{144}ij\,t\tau_{10},
\qquad
\tau_{10}i=8I+jt,\quad tj=10I .
\]
It has exact trace 1,120 on the 1,440-dimensional
\(\Lambda^2\mathbb R^{10}\otimes S_{32}\) space and commutes with all 45
spatial Lie generators. Its image is the two chiral 560-dimensional
gamma-traceless twoform-spinor representations. The displayed \(U(h)\)
has nine spatial terms. The projector gives 45 nonzero terms and zero
spatial gamma trace; the same constant return has
\(\lambda_{1,10}(Y P_{560+560}U(h))=-1400/3\).

This establishes a **charge-indexed** representation-distinct path:
view \(U\) as \(S_Q\otimes(A/K_A)\to W_{1408}\) and \(Y\) as
\(W_{1408}\to S_Q\otimes(A/K_A)\). At least one irreducible Spin10
560 summand lies in the image of \(U\), and \(Y\) is nonzero, hence
injective, on it. The unsymmetrized charge-indexed composite \(YU\)
therefore has rank at least 560 on the auxiliary quotient. A path
factoring through the old fermion space has rank at most 352 before
gauge, or 320 after the fixed gauge quotient, so this composite cannot
be merely a factorization through that old field space.

The charge-indexed rank statement alone is **not** a fixed-pair
closure result. The separate exact fixed-pair test below gives a
more specific rank lower bound. The exact 560 projector receipt is
`new_fermion1408_spin10_560_probe.json`
(SHA-256 `4851a28aa108355134638759d2ebc6877188e818d3701c365d94a13b13793249`);
an independent replay is pending.


## Fixed charge-pair quotient-image rank

For \(p=e_0\) and the equal charge pair \(\alpha=\beta=0\), a
605-coordinate ambient tensor basis was projected onto the exact
429-dimensional hook summand. The new \(Y_0U_0\) hook block has rational
rank 374. The archived old return \(X_0:F_{\rm old}\to A\) has hook
projection rank 243, and the displayed joint gauge image \(K_A\) has
hook projection rank 55. The exact rational rank of their combined
hook projection is 273. Adding the new block raises it to the full
hook rank 429. The **difference is 156** independent target quotient
image directions beyond the **archived** old-X0 return image plus K_A
for this fixed charge pair. The equal-charge anticommutator
contributes \(2Y_0U_0\), so the nonzero scalar factor does not change
the rank statement.

This compares target-image subspaces only. It does not say the entire
new anticommutator equals the required translation modulo gauge,
or that the remaining old-boson/auxiliary blocks close. The test uses
sparse exact rational RREF, agrees at two primes, and verifies all
cyclic and metric-trace hook relations on every matrix column. Receipt:
`new_fermion1408_hook_fixed_rank.json`
(SHA-256 `2ae6dbbb259fef12eb13220ac253298c2521c3790b593c9ae41866377d983278`).
An independent replay with fresh primes and a separate rational upper-rank
calculation passed: `new_fermion1408_hook_fixed_rank_independent_audit.json`
(SHA-256 `0ecd7ddbfb2ba934423a2d65b775dd70db15e3db7214ffeac45de5979e80ba7f`).

Receipts:

- Typed three-map Lie test: `results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion1408_hook_h3_variance.json`, SHA-256 `0a0e54ed5a01b7026593a6097eee7d22ae69b98eb9887a7aaad08015268f59a6`.
- Hook Hom3 independence and gauge-row kernel: `new_fermion1408_hook3_form1_gauge_rank.json`, SHA-256 `f070360098daef5237f52430dbea6f892c9b2252805590568b656af73541cf34`.
- Full 32,768-input source descent and nonzero quotient witness: `new_fermion1408_hook3_source_descent.json`, SHA-256 `62ee8029fca3ddaa5e8d66f5c24ac297f9a1d916ba515740699de363f176d7b8`.
- Independent full-source replay: `new_fermion1408_hook3_full_source_independent_audit.json`, SHA-256 `9ff5b3abee099d585037deeee2e9c3c445f3e94ceeee2e7ee8f6ba1f26c95603`.
- All 45 spatial quotient functional identities on the joint gauge image: `new_fermion1408_three_source_holdout.json`, SHA-256 `f7782f27e06389863a7801281ec605008f0619f2ce28dd4f6632e0684ae1b84c`.

The full-source zero and nongauge witness have an independent replay.
The result is scoped to the specified polynomial \(U\), fixed ten-copy
\(A,K_A\), and the concrete constant hook return \(Y\).
