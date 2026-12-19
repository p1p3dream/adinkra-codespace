# Mixed fourth moment of the full metric residual

The normalized two-angle numerator is \(N(t,h)=(1+t^2)^6(1+h^2)^6 f(t,h)\), with \(f\) the genuinely \(H\)-averaged full-residual overlap. This note evaluates only \([t^2h^2]N\), not a two-plane finite-angle value or the projected scalar.

The two compact half-angle spin factors on each slot are \(I\pm it\Gamma_0\Gamma_n\) and \(I\pm h\Gamma_1\Gamma_m\). The bra and ket have longitudinal weight zero, so longitudinal averaging drops out after summing the full coefficient. Choose two distinct positions for each plane, allowing both planes to use the same position. On a doubled slot use the ordered matrix product, not a scalar count of switches. Since the transverse axes are orthogonal, the two spin generators commute pointwise.

Precisely the singly switched slots exchange halves. None of the three lambda slots or the spectator can switch once, and the theta wedge must have equally many singly switched radical and active positions. Per input monomial there are 90 disjoint position patterns, 240 with one doubled slot, and 66 with two doubled slots. Apply the ordered-frame fourth moment
\[
 \mathbb E[n_a n_b m_c m_d]=
 (10\delta_{ab}\delta_{cd}-\delta_{ac}\delta_{bd}-\delta_{ad}\delta_{bc})/792 .
\]
This follows by averaging \(m\) conditional on \(n\): the conditional covariance is \((I-nn^{\mathsf T})/8\), and the remaining second and fourth spherical moments have denominators 9 and 99. Two time-direction gamma factors supply \(i^2=-1\). The implementation merges the Clifford terms and exterior signs, contracts \(q_0\), restricts to the harmonic top, and only then sends coefficient requests to the full residual comparison circuit.

After merging, the bra has 24,900 nonzero terms, the raw top has 41,741, and the harmonic top has 81,274. The final circuit has 104,305 distinct coefficient requests. The raw numerator residue is 64630, or **35266 modulo 65521** in the finite-comparison normalization. Removing the denominator of the overlap gives \([t^2h^2]f=57936\bmod65521\). The bounded local run took 57.81 seconds, with command max RSS 1,299,742,720 bytes.

The coefficient arithmetic is exact modulo the good prime. The cofactor routine uses signed integer-valued binary64 operations with a bound below \(2^{53}\) on absolute sums, then reduces the exact integers. Twelve separate coefficient requests agree with the integer implementation. No old single-plane value was recomputed.

For the radial remainder write \(p=1+\det U,\ q=\operatorname{tr}(U^{\mathsf T}U)+2\det U\) and \(f=E(p)+(q-p^2)g\), with \(E\) from the completed single-plane restriction. If the known numerator coefficients on that line are \(M_0,M_2,M_4\), then
\[
 [t^2h^2]f=[t^2h^2]N-12M_2+36M_0,\quad
 [t^2h^2]E=42M_0-12M_2+2M_4 .
\]
Since \(q-p^2=-16t^2h^2+\text{higher terms}\), this mixed coefficient gives the actual remainder value
\[
 g(2,4)=\frac{6M_0+2M_4-[t^2h^2]N}{16}.
\]
Numerically this gives \(g(2,4)=8604mod65521\). This is one new linear datum on the seven-dimensional bandlimited two-plane remainder, not seven finite-angle evaluations. The full projected scalar and the source-image question remain open.

[Receipt](p05_full32_nonminimal_metric_mixed_t2h2-20261203.json). Checker: p05_full32_nonminimal_metric_mixed_t2h2.py.
