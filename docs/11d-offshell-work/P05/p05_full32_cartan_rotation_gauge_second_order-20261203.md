# The null-rotation gauge class is obstructed at second order on the pinned trait

**Result.** The literal Cartan gauge class \(z_{\rm rot}\) passes first order but **does not lift modulo \(\delta^3\)** on the pinned unramified momentum trait. The obstruction survives all 19 freedoms in the first-order primitive. This rules out a regular gauge parameter with this leading class on this trait, not all changes of gauge or all off-shell completions.

## Retain the entire first-order solution set

Use the [first-normal receipt](p05_full32_cartan_rotation_gauge_first_normal-20261203.json) for the literal \(z_{\rm rot}\) and retain the same normal operator \(D=Q'_\ell\). Write \(v_0=z_{\rm rot}\) in ghost degree two. The second-order condition on \(v_0+\delta v_1+\delta^2v_2\) is
\[
 d_k v_1=-D v_0,\qquad d_k v_2=-D v_1.
\]
The operator \(d_k\) preserves radical count and \(D\) raises it by two. Starting with count two, the relevant parts of \(v_1\) and \(v_2\) therefore have counts four and six. Other-count coefficients cannot cancel either projected obstruction. The trait preserves compact Spin(9), and the active Clifford action is unchanged, so other compact types or corners cannot cancel the projected vector equations either.

The count-four vector cochain basis has \(20+25+8=53\) columns. First-order rank is \(34\); the checker verifies a particular solution \(u\) and an exact kernel basis \(K_1,\ldots,K_{19}\) on all evaluation coordinates. These exhaust the affine family
\[
 v_1=u+\sum_{i=1}^{19}c_i K_i .
\]
No conclusion is drawn from testing only the originally saved particular \(u\).

## A characteristic-zero dual contradiction at order two

The count-six ghost-two vector basis has \(33+49+20=102\) columns. The second-order question is whether
\[
 -Du \in \operatorname{im}[\,d_k|_{\text{count }6}\ \ DK_1\ \cdots\ DK_{19}\,].
\]
Select 73 evaluation rows of the augmented system. On these rows the 121 unknown columns have rational rank \(72\); appending \(Du\) gives rank \(73\). The receipt supplies a rational dual row that annihilates all 121 unknown columns and pairs to \(1\) with \(Du\). This proves inconsistency even on the selected rows; no higher-order computation is needed. The same obstruction applies if the initial representative is changed by a null boundary: such a difference can be removed by subtracting the corresponding regular \(Q_{k+\delta\ell}\)-boundary.

The basis reconstruction uses the [dense Cartan orbit](p05_full32_cartan_count5_cohomology-20261203.md). The stabilizer kernels are verified rationally and match independent compact character dimensions in every bidegree. The sparse C++ helper only selects modular pivots and proposes rational reconstructions. Every reconstructed basis is verified on the literal stabilizer equations, the complete first-order affine family is checked in characteristic zero, and the final contradiction is a rational identity. No inference of inconsistency is made from a residue field.

For the changed-gauge condition \(d_B\pi(a)=0\), the specified leading Cartan cycle is admissible through order one but cannot be the leading class of a regular solution on this trait. This is a one-class, one-trait obstruction. It does not decide other parameter directions, a gauge with different hypotheses, or the spectrum of a different construction.

[Replay checker](../../../scripts/offshell11/p05_full32_cartan_rotation_gauge_second_order.py), [sparse pivot helper](../../../scripts/offshell11/p05_cartan_sparse_mod_kernel.cpp), and [exact receipt](p05_full32_cartan_rotation_gauge_second_order-20261203.json).
