# First nonduplicate 1408 auxiliary-fermion gate

**Superseded operator convention.** The calculations below used numerical
index equality between dual auxiliary two-form slots and the primal
two-form-spinor (W_{1408}). Exact boost checks require raising and
lowering those slots with (\eta_a\eta_b\). The projector rank 1408,
character inventory, and joint-gauge separator relation remain valid, but
the displayed operator values (256/9\), (-3856/9\), and the two-source
determinant (-4096\) are not valid typed-operator conclusions. Corrected
v2 receipts are being independently audited; do not use this note as a
1408 quotient-map or no-go certificate.

The gamma-traceless twoform-spinor (W_{1408}) has an explicit local
hook429-to-(W)-to-hook429 channel. Its first matrix element is nonzero
on nongauge auxiliary classes, but the standalone channel does **not**
descend through the existing auxiliary gauge image. A two-source repair
using the most direct form165 channel also fails a bounded gauge test.
This is not a no-go for all 1408 couplings.

## Exact projector and first matrix element

For (W\in\Lambda^2V\otimes S), set
\(\tau(W)_b=\sum_a\Gamma_a W_{ab}\),
\(i(\phi)_{ab}=\eta_a\Gamma_a\phi_b-\eta_b\Gamma_b\phi_a\),
\(t(\phi)=\sum_a\Gamma_a\phi_a\), and
\(j(s)_a=\eta_a\Gamma_a s\). Exact Clifford reduction gives
\(\tau i=9I+jt\) and \(tj=11I\). Hence (\tau i\) has eigenvalues
9 on the 320 and 20 on the 32, and
\[
P_{1408}=I-\frac19i\tau+\frac1{180}ijt\tau
\]
projects onto (\ker\tau\), of rank 1408. The producer checks all
352 basis identities for \(\tau i\), all 1,760 basis vectors for
\(\tau P_{1408}=0\), and exact projector trace 1408.

Take the integral hook429 source with
\(A_{0,12}=2\), \(A_{1,02}=1\), \(A_{2,01}=-1\). Its cyclic sum and
trace vanish. At (p=e_0\), the degree-one map
\(A\mapsto P_{1408}(p^iA_{i,ab}\epsilon_0)\) has 55 nonzero terms.
The constant (C\Gamma_i\) return followed by the archived integral
Young projector gives (H_{429}(0;12)=256/9\) for return charge 0.
Producer receipt:
`results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion1408_hook429_probe.json`
(SHA-256 `712682d0978456f22167aafb6ebd21eb895632a4d81b30eb01c6004e993c62eb`).

This output is not merely a gauge coordinate. On every one of the 1,024
joint-gauge charge/spinor generators at (e_0\),
\(H_{429}(0;12)=20F_{165,X0}(0,1,2)\). Thus the functional
\(\lambda=H_{429}(0;12)-20F_{165,X0}(0,1,2)\) annihilates (K_A\).
The pure-hook input has \(\lambda=2\), and the pure-hook output has
\(\lambda=256/9\). Exact separator receipt:
`new_fermion1408_hook429_quotient_probe.json` in the same directory
(SHA-256 `21e4c7685acff02b9497161352cf07be4286191d3b7765b5c4c32ce53e51e6ba`).

## Gauge descent fails for the standalone channel

Apply the candidate map to the genuine joint-gauge generator
\(X_{14}K_\psi(e_0)\epsilon_0\). Its hook429 component with first
vector index zero has two nonzero twoform slots:
\((0,2):-27\), \((1,2):-20\). After (P_{1408}\) and the same return,
\(\lambda=-3856/9\neq0\). Therefore the standalone hook429 channel
does not induce a map on (A/K_A\). Its exact receipt is
`new_fermion1408_hook429_gauge_canary.json`
(SHA-256 `a18f90721a31e9bdeb90d3616acf0388c68095b832994a3b400b5c1244f3d278`).
Independent audit of projector, matrix element, separator, and gauge
counterexample:
`new_fermion1408_hook_independent_audit.json`
(SHA-256 `66f515206e647cb804e52e7f6507158065ada5ec295015a4e1552ce82840da5b`).

The natural form165-X0 source map
\(A_{abc}\mapsto P_{1408}(p^iA_{i,ab}\epsilon)\)
does not cancel this gauge failure by itself. On fixed new and return
charges (0,0\), two joint-gauge inputs give the exact hook/form source
response rows
\[
(-3856/9,-128/9),\qquad(1264/9,128/9),
\]
with determinant (-4096\). The two-source span has no nonzero
gauge-annihilating combination for this separator. Receipt:
`new_fermion1408_two_source_gauge_screen.json`
(SHA-256 `2d9b9330a409641d27d59e5c6cd4e531c2a9c203645971eb41d488be72ade914`).
Its independent all-1,024-cell audit is
`new_fermion1408_two_source_independent_audit.json`
(SHA-256 `5fc2e26af1b4f43adf8eb1c49ede6f2a4a4407979e890578640c632957a75001`).

The audited B5 character inventory leaves **20** degree-one
auxiliary-to-(W_{1408}) source channels across the ten auxiliary copies.
Only two were tested here. Before any 1715-rank claim, an admissible
source combination must annihilate all joint-gauge classes modulo a
specified (W_{1408}) gauge image, and its return must descend back to
(A/K_A\). No such combination is yet certified.
