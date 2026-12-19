# Full metric residual at the first nonidentity single-plane angle

The actual \(H\)-averaged overlap of the full \(s=D^*r\) with the evaluation adjoint \(b\) at half-angle tangents \((1,0)\) is **\(32694\bmod65521\)** in the finite polynomial comparison normalization. This is not a control-only overlap, nor the weighted projected scalar.

For a single mixed plane, longitudinal SO(2) conjugation drops out since the literal short bra and full ket have boost zero. The remaining transverse axis \(n\) is uniform on \(S^8\). In each spinor slot the dual lift has factors \(c I\) and \(\pm i s\Gamma_0\Gamma_n\), where \(c=\cos(\theta/2)\) and \(s=\sin(\theta/2)\). The second term exchanges halves. The three lambda slots and spectator in both adjoints are active, so those four slots never switch in a surviving term. In the theta wedge a switch must be balanced between a radical and an active position. The possible counts are zero, two (12 position pairs), and four (15 choices of two radicals together with both actives). For the two-switch terms use \(\delta_{ij}/9\); for the four-switch terms use the sum of three Kronecker pairings divided by \(9\cdot11\). The exterior signs are applied before merging the bra coefficients.

After pairing, the two new averaged bras have 504 and 8,808 terms. Applying \(q_0\), restricting to the literal top, and taking the harmonic/Fischer representative before the cofactor circuit leaves 3,190 and 47,779 distinct coefficient requests for the full residual. In the finite-comparison normalization the angular numerator is
\[
 f(t,0)=\frac{M_0+M_2 t^2+M_4 t^4}{(1+t^2)^6},\qquad
 (M_0,M_2,M_4)=(31290,37380,58116)\pmod{65521}.
\]
Here \(t=\tan(\theta/2)\). The independently sealed first angular moment equals \(54M_0-9M_2=42820\pmod{65521}\), checking the switch phase, averaging and angular scale. The four-switch term is new and is not inferred from the zeroth and first moments.

All six nonidentity single-plane nodes in the earlier 20-node formula are now evaluated. That formula's known weighted sum is \(27570\pmod{65521}\), with 14 two-plane nodes missing. The [further exact remainder rule](p05_full32_nonminimal_metric_two_plane_remainder-20261203.md) replaces this with thirteen two-plane nodes. The full projected scalar is still open.

The local contraction took 85.45 seconds elapsed, with command max RSS 1,084,145,664 bytes. No second contraction or enlarged sparse cap was used. [Receipt](p05_full32_nonminimal_metric_single_plane-20261203.json). Checker: p05_full32_nonminimal_metric_single_plane.py.
