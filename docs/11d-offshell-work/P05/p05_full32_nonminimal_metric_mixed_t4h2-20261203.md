# Six-insertion mixed coefficient of the full metric residual

This calculation uses the full harmonic residual \(D^*r\). It asks for \(N[2,1]=[t^4h^2]((1+t^2)^6(1+h^2)^6 f)\), not a finite-angle overlap, the final projected scalar, or a new field fit.

Select four distinct slots for the first spin factor and two for the second. For a doubled slot use the ordered product of the two Clifford moves; since the ordered transverse frame is orthonormal, the two bivector generators commute on that frame. The Wick-time factor is \(i^4=1\). In the disjoint case there are six singly switched slots. Only theta slots can switch once, and at most four theta slots can switch while preserving the six-radical/two-active count, so the disjoint case vanishes identically. The actual allowed position counts are 480 with one doubled slot and 540 with two, per literal seed monomial.

Conditional averaging gives
\[
 \mathbb E[n_{a_1}\cdots n_{a_4}m_bm_c]
 =\frac{\delta_{bc}\mathbb E[n_{a_1}\cdots n_{a_4}]
       -\mathbb E[n_{a_1}\cdots n_{a_4}n_bn_c]}8 .
\]
On the common denominator \(8\cdot9\cdot11\cdot13=10296\), pairings containing the two \(m\) positions paired together have coefficient 12, and the other pairings have coefficient \(-1\). The exact pairing table is traced over the two \(m\) positions and checked against the fourth spherical moment on every transverse quadruple. Equal axis tuples are merged before the Clifford action; equal bra terms and exterior signs are merged before harmonic-top and cofactor requests.

The merge combines 8,649 nonzero axial moment tuples into 441,422 bra terms. The raw top, harmonic top, and merged cofactor request counts are 709,475, 1,494,425, and 1,075,626. Twelve coefficient requests independently agree with the integer evaluator; the bulk signed binary64 arithmetic is bounded below \(2^{53}\) before exact reduction modulo the prime.

The raw contraction is \(34136\bmod65521\). In the bound finite-comparison convention, **\(N[2,1]=30492\bmod65521\)**. The switch-rule partial sum becomes \(6473\bmod65521\), with five distinct coefficients still missing. The run took 603.96 seconds elapsed with command max RSS 2,155,364,352 bytes. It was the only new residual contraction; no finite-angle duplicate or earlier coefficient replay was run.

For the bandlimited radial reconstruction, put \(f=E(p)+(q-p^2)g\), \(p=1+\det U\), \(q=\operatorname{tr}(U^{\mathsf T}U)+2\det U\). With \(T=t^2,H=h^2\), the normalized contribution of \(E\) is
\[
 M_0(1+TH)^6+M_2(1+TH)^5(T+H)+M_4(1+TH)^4(T+H)^2 .
\]
The remaining contribution is \(-16TH(1+T)^4(1+H)^4g\). Thus the new coefficient also gives the exact first radial derivative datum
\[
 Cg(2,4)=9\left(4g(2,4)+\frac{N[2,1]-5M_2}{16}\right).
\]
It uses \(p=2-2T+O(T^2,H)\), \(q=4-8T+O(T^2,H)\), and \(C|_{(2,4)}=18\partial_p+72\partial_q\). Numerically \(Cg(2,4)=57962\bmod65521\). The reflected coefficient \(N[1,2]\) follows by symmetry without a second contraction.

[Receipt](p05_full32_nonminimal_metric_mixed_t4h2-20261203.json). Checkers: p05_full32_nonminimal_metric_mixed_t4h2.py and its C++ bra-merging kernel.
