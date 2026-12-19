# Typed 1408 hook/form source screen

The gamma-traceless twoform-spinor (W_{1408}) remains a possible
**nonduplicate** fermionic auxiliary representation, but its first two
explicit source channels do not descend to the fixed auxiliary quotient.
No (A\to A) rank increment is certified.

The archived auxiliary hook429 and form165 coordinates are dual tensor
slots. The (W_{1408}) projector is constructed in primal
\(\Lambda^2V\otimes S\). Exact (J_{01}) tests require raising each
twoform source slot by \(\eta_a\eta_b\), and lowering the twoform slots
by the same factor before the return Young projector. Raw numerical index
equality fails the boost test. This corrects the earlier fixed-frame
diagnostic in `direct-splitting-p04-1408-hook-gauge-screen-20261031.md`.

The projector is unchanged:
\[
P_{1408}=I-\tfrac19i\tau+\tfrac1{180}ijt\tau,
\qquad \tau i=9I+jt,
\qquad tj=11I.
\]
It has exact trace and rank 1408. On the integral hook429 source
\(A_{0,12}=2,A_{1,02}=1,A_{2,01}=-1\), the typed degree-one
contraction and typed constant return give
\(H_{429}(0;12)=320/9\) at (p=e_0\), charge pair (0,0\).
Producer:
`results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion1408_hook429_probe_v2.json`
(SHA-256 `87461b5804553388d519fc119b30c4020fdff31762b93931622e63ef18935626`).
The return-tensor covariance canary checks three held-out basis tensors
under all 55 Lorentz generators and detects the omitted-metric mutation:
`new_fermion1408_return_variance_v2.json`
(SHA-256 `4de130d2182f02bbdc0b9e61040e23e4cdadc8d3fe0d70c8d01e9c7824ceb99f`).
The independent corrected-bridge audit is
`new_fermion1408_v2_independent_audit.json`
(SHA-256 `aa56d02df0c618825364a11248c849e3301814d929974a0dc379bd604ea2d6c8`).

The exact joint-gauge separator
\(\lambda=H_{429}(0;12)-20F_{165,X0}(0,1,2)\) is unchanged. It
annihilates all 1,024 (X_\beta K_\psi(e_0)\epsilon\) generators.
The pure hook source has \(\lambda=2\); the typed return output has
\(\lambda=320/9\). Receipt:
`new_fermion1408_hook429_quotient_probe_v2.json`
(SHA-256 `15cdd29fd8ff42aa2f42af7ef16f0c0ac2905f46db9`).

The standalone hook source does not define a quotient map. The genuine
gauge generator (X_{14}K_\psi(e_0)\epsilon_0\) has hook first-vector-zero
twoform slots ((0,2):-27,(1,2):-20\); the typed contraction/return
produces \(\lambda=-5360/9\neq0\).
Receipt: `new_fermion1408_hook429_gauge_canary_v2.json`
(SHA-256 `6ae547955df79350043a54b481e034c09bc262aacc2429f7985f59127018f5e6`).

Adding the natural form165-X0 contraction alone cannot repair this.
For fixed new and return charges (0,0\), two joint-gauge inputs give
the hook/form response rows
\[
(-5360/9,-160/9),\qquad(1040/9,160/9),
\]
whose determinant is \(-25600/3\). The two-source gauge response has
rank two. Receipt: `new_fermion1408_two_source_gauge_screen_v2.json`
(SHA-256 `b981720dd89d14e388ae075e0d0b662c4c1652bcc8ac71fc05428cea02c436ee`).

The complete ten-copy (A\to W_{1408}) degree-one Hom space has 20
channels. This test covers only two, and fixes one return channel and
one quotient separator. A complete source-kernel and (W_{1408})
gauge-graph calculation is still required before any 1715-rank claim.

A subsequent **three-source** necessary screen adds a second hook429
channel, (\eta_a\eta_b\eta_iH_{i,ab}\Gamma_i\Gamma(p)\epsilon\).
For fixed new/return charges (0,0\), the exact coefficient vector
\((1,-9/10,7)\) on hook contraction, hook gamma, and form contraction
annihilates the same (\lambda\) on all 1,024 joint-gauge inputs while
sending the pure-hook nongauge class to \(\lambda=-112/9\). This does
**not** establish full gauge descent: other quotient coordinates,
charges, and auxiliary copies have not been screened. Producer:
`new_fermion1408_three_source_lambda.json`
(SHA-256 `b4dced411b23262f1a7f5c7f0809600a10a98b343f10acdfa27dabb6c273535d`).
Independent all-1,024-row audit:
`new_fermion1408_three_source_independent_audit.json`
(SHA-256 `e40deaa6656d35c8be22f9f7cd99ac9c66bf43ea70cab51c78684efdd268322f`).

The next spatial separator rejects this specific three-source combination.
For every spatial pair (1\leq a<b\leq10),

\[
\lambda_{ab}=H_{429}(0;ab)-20F_{165,X0}(0,a,b)
\]

annihilates the joint gauge image at (p=e_0). Although the displayed
combination kills \(\lambda_{12}\) on all 1,024 gauge generators, its
outputs have 896 nonzero entries across the 45 spatial separators. The
first is the genuine gauge generator with \(\epsilon=0,\beta=16\), for
which \(\lambda_{23}=-120\). Thus the three-source combination **does
not descend** to \(A/K_A\). Its nonzero pure-hook matrix element is an
ambient coupling, not a quotient map. This is not a no-go for the full
20-dimensional source Hom, six-dimensional return Hom, or a changed gauge
graph. Receipt: `new_fermion1408_three_source_holdout.json`
(SHA-256 `f7782f27e06389863a7801281ec605008f0619f2ce28dd4f6632e0684ae1b84c`).

A later complete hook429 source-basis test found the distinct
\(H_1-H_2+H_3\) channel, which annihilates the full displayed \(K_A\)
in all 32,768 charge/gauge combinations while remaining nonzero on a
quotient source. See
`direct-splitting-p04-1408-hook-source-descent-20261031.md`.
