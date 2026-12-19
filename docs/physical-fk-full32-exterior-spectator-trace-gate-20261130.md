# Exterior-only gauges cannot recover one physical simple; a trace-coupled test also fails

30 November 2026.

The [single-scalar matrix obstruction](physical-fk-full32-exterior-scalar-L-matrix-gauge-20261130.md) leaves open tensor-valued exterior gauge operators. A separate rank argument now rules out **all** those operators if the old field factor remains a spectator. It also rules out letting the metric, three-form and gravitino sectors act as three independent spectator blocks. Outside that class, an explicit gauge using a genuine old metric trace map passes constant rank and has a polynomial kinetic with no nonnull Euler modes, but its changed null module still has a large socle defect.

## Rank-drop screen for arbitrary exterior-only gauges

Work after the inherited ordinary gauges at nonzero momentum. The old quotient has dimensions \(55\), \(120\), and \(320\) for the metric, three-form, and gravitino, respectively, with the last sector odd. Total dimension is \(495\). The exact ranks are \(11,45,32\) for the three underlying ordinary images and are constant on the punctured momentum space.

Suppose the extra actual gauge image on the inherited quotient is \(U_{\rm ext}(p)\widehat\otimes H_{\rm old}(p)\). The exterior module and parameters may have arbitrary finite Lorentz tensor labels, and its polynomial gauge may use arbitrary covariant derivative operators, not just functions of a scalar. The hypothesis is on the **actual image**, not the number or form of its displayed generators. Assume \(U_{\rm ext}\) is charge-stable, with the charge acting only on this factor. At nonnull momentum the full complex active algebra has simple dimension \(65{,}536\), with \(32{,}768\) in each parity. At nonzero null momentum its nondegenerate active part has simple dimension \(256\), with \(128\) in each parity. Hence the two relevant image dimensions per parity on the exterior factor differ by a nonnegative multiple of \(128\). Nonnegativity follows from polynomial specialization; using the inherited old gauges does not change it since those ranks are constant. Tensoring with the old quotient multiplies the difference by \(495\), regardless of its parity split, because the two exterior image parities agree. Thus any positive total drop is at least **\(63{,}360\) per parity**, already above the maximum allowed physical Euler count \(128\).

The same proof works when the three old sectors have independent exterior gauge images, each still factoring through the identity on that sector. The three rank drops are independently nonnegative, since the summands are separate. The possible positive sum is therefore at least \(128\cdot55=\mathbf{7{,}040}\) per parity, even when the eventual kinetic mixes the sectors.

If the total rank drop is zero, the actual gauge quotient is locally free through the nonzero null fibre by a unit rank minor. Under the finite, genuinely Lorentz-equivariant, strict and formally paired hypotheses, the [directional even-simple theorem](physical-fk-full32-flat-gauge-even-simple-gate-20261129.md) then excludes exactly one active simple: its radical acts trivially, which is the theorem's required physical-kernel condition. Thus neither a positive drop nor zero drop works in the declared spectator classes. Nothing here restricts arbitrary new gauge maps coupling individual old field components or changing the exterior action itself.

## Explicit test outside the spectator class

On the ordinary old metric quotient, use a Lorentz scalar insertion and curvature trace
\[
 I(a)=a\eta,\qquad R(h)=p^\mu p^\nu h_{\mu\nu}-q\,\operatorname{tr}_\eta h,\qquad q=p^2 .
\]
The trace annihilates the literal symmetric gradient; it is nonzero at every \(p\ne0\), including null. The insertion class is nonzero because a full rank metric is not a symmetric gradient of rank at most two. Thus \(A=IR\), extended by zero on the other old sectors, is rank one on the inherited quotient at all nonzero momenta. Since \(RI=-10q\), it satisfies \(A^2=(-10q)A\): it is scalar projection times \(-10q\) nonnull and rank-one nilpotent at null. In particular the displayed maps do not split this line by any regular normalization through \(q=0\).

On the original raw exterior-old field take the new actual polynomial gauge generator \(L\widehat\otimes A\), with \(L\) the [symplectic \(D\)-quadratic](physical-fk-full32-exterior-symplectic-D-gauge-20261130.md). This is not an exterior-only gauge tensored with the identity on one of the old sectors. It commutes with all exterior charges and preserves the actual old gauge. Its image on the inherited quotient is \(\operatorname{im}L\widehat\otimes\operatorname{im}I\) at every nonzero point, by the rank-one calculation. It therefore has constant actual rank \(1{,}725{,}759{,}488\) per parity, not 495 copies of that rank.

There is a useful nonshell action control. Let \(P(L,q)=\prod_{j=1}^8(L^2-4j^2q)\), \(P_0=P(0,q)\), and \(\beta=-10q\). In the original tensor kinetic insert
\[
 \mathcal P=\beta P_0\,1+(P(L,q)-P_0)\widehat\otimes A .
\]
The old metric action pairs \(I(1)\) with a nonzero constant times \(R\), as follows from the normalized timelike metric action and degree-two Lorentz covariance. Thus \(A\) is self-adjoint for that action. The paired exterior self-adjointness of the even \(L\) gives formal pairing for \(\mathcal P\). The identity \(A^2=\beta A\), together with \(LP=0\), makes it gauge-null. For \(q\ne0\) the \(\ker A\) block is scaled by \(\beta P_0\) and the rank-one image block by \(\beta P(L,q)\); both are nondegenerate after the actual gauge. So the proposed action has no extra nonnull Euler modes. This does **not** prove an exact old-action pullback for the changed quotient.

## The coupled gauge still leaves excess modes at null

At the null fibre the old insertion spans one line. Because the exterior charge acts on the first factor only, the actual quotient consists of one truncated exterior factor \(S/\operatorname{im}L\) along that line and 494 unchanged exterior factors along a vector-space complement of it. This is a charge-module computation at the fibre, not an invariant or polynomial splitting of the old metric trace line.

After extraction of the active \(256\)-dimensional matrix factor, each old slot gives 256 generating labels for the Boolean module of the symplectic \(L\) calculation. Each free factor has radical top and socle of dimension 256. The truncated factor has top 256 and socle at least \(1{,}430\cdot256\). Thus the full null source has top \(126{,}720\) and socle at least \(492{,}544\), whereas the opposite paired dual has socle \(126{,}720\). Every paired Ward kinetic sends the first socle into the second, so its reduced kernel has dimension at least \(365{,}824\). Restoring the active charge factor gives **\(46{,}825{,}472\) Euler modes per parity**. Coupling the old trace reduces the excess from the all-spectator \(L\) gauge, but still cannot produce one physical simple.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-exterior-spectator-trace-gate-exact.json) and [checker](../scripts/fk/seal_component_full32_exterior_spectator_gate.py) bind the earlier flat, crossing and scalar results, test the symbolic trace gauge identities, and verify the rank and socle arithmetic. The new conclusions are scoped: a successor in this exterior framework needs a more selective coupling to the old component complex, not increased numbers of exterior-only gauge operators or this single trace projection.
