# P05: Independent exclusion of total rank four with visible rank two

This gives an independent proof of the rank-four/visible-two exclusion. The argument uses three projected probe columns per tensor and a polynomial test of the resulting visible two-plane. It does not replay the full rank-four factor proof.

Both invisible pairs must be active, and the visible two-plane and the common off-image direction lie in \(TN\). On each pair let \(k\ne0\) annihilate the off-image row. Retain one projected column along \(k\) in each of the three two-column probe groups. The off-image term vanishes on these columns. Its invisible Schur block also vanishes on this direction, since total rank four and one off-image escape force zero residual restriction to the escape kernel. The projected \(19\)-square has only the supported visible rank-two update. Its rank is \(8+2s'+t'\), so the rank-nine cap forces its projected graph mismatch to vanish.

Middle projection fixes \(Zk=Z_0k\). The two outer channel equations give
\[
 Q[A\operatorname{diag}(k,k),B\operatorname{diag}(k,k)]=0,
 \qquad Q=P^\dagger.
\]
The matrix in brackets has rank four at every projective \(k\). Hence its image is exactly the four-plane \(\ker Q\). The partner exchanges the two pinned maps \(A,B\). If the two lines \(k_L,k_R\) were distinct, the combined two projected domains would exhaust all four input directions and the two four-planes would span \(\operatorname{im}[A,B]=\mathbb C^6\). They cannot both equal \(\ker Q\). Thus there is a single projective \(k\) for both pairs.

The checker constructs a homogeneous quadratic two-row frame \(Q(k)\) for that kernel annihilator. The maximal minors have unit gcd on the finite patch and the leading frame has rank two at infinity. Since the original core rank is at most one, split it into outer and middle:

* If the outer core is zero, the compressions of \(G_{02},G_{20},G_{00}-G_{22}\) vanish. Their coefficient rows span all nine homogeneous \((2,2)\) monomials in \(k,\bar k\), which cannot all vanish for nonzero \(k\).
* If the outer core has rank one, the middle core is zero and fixes the inverse metric. Substitute it into the outer form and take every two-square minor. These coefficient rows span all 25 homogeneous \((4,4)\) monomials in \(k,\bar k\), again impossible.

The coefficient matrices are exact over \(\mathbb Q(i)\). The recorded nonzero square minors over the split prime 1009 certify nonzero rational Gaussian determinants, with denominators checked before reduction. This is not a modular search for feasible physical parameters. Both projective patches are covered.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_visible_two_projected_no.py) · [Receipt and nonzero coefficient minors](p05_doublet_carrier_rank4_visible_two_projected_no-20261202.json).
