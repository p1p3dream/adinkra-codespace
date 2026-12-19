# Paired metric saturation and the highest-weight obstruction

In a normalized timelike Clifford carrier with invariant definite sign blocks, suppose both ordinary traceless metric and gamma-traceless gravitino sections live wholly in the positive block and their readouts are the signed adjoints of the same isometric sections. This cannot realize the ordinary forward metric arrow, regardless of exterior supports.

The archived symmetric closure compares the symmetrized product using \(\mathrm{FB6}\) to \(12\delta_{ab}\) modulo actual gauge. So the strictly closed ambient generators must satisfy \(Q(q)^2=\|q\|^2\) at \(p=e_0\) for real charges. For real traceless \(h\) the literal \(F(q)h=-J h_{ij}\gamma_jq/2\) has no gamma trace. The spatial Clifford relations give
\[
 \|F(q)h\|^2=\tfrac14\|h\|_{\mathrm{Frob}}^2\|q\|^2
             =\|h\|_{G_B}^2\|q\|^2 .
\]
For the paired readout \(R_F=G_F^{-1}I_F^\dagger H_F\), \(I_F R_F\) is the signed orthogonal projector. It sends \(Q(q)I_Bh\) to \(I_FF(q)h\) of equal norm by the Clifford square. The orthogonal residual lives entirely in the definite positive block and has zero norm, hence vanishes. The equality of the bilinear maps extends to complex \(q,h\).

Choose \(n=(1,i,0,\ldots,0)\), \(h=nn^T\) of highest weight \(2e_1\). The charge annihilator \(\ker(\gamma_1+i\gamma_2)\) is the first-plane \(+i\) eigenspace, by \(M^\dagger M=2(I+i\gamma_1\gamma_2)\). It has eight first-positive weights per charge chirality. In the Fock model the eight first-positive creators force their modes occupied; the eight first-positive opposite-chirality contractions force the dual first-negative modes empty. This pins one occupation word of degree 8, weight \(4e_1\). It is highest because it uniquely maximizes the first coordinate; any positive root either raises that coordinate or preserves it and changes the weight. The common kernel in the full carrier is that line tensored with the multiplicity. An embedded highest vector of weight \(2e_1\) would therefore require multiplicity highest weight \(-2e_1\), which is not dominant. Mere occurrence of the weight \(-2e_1\) would not fix this.

This covers the signed \(54_+\oplus1_-\) carrier and requires the next candidate to give nonzero negative support to at least one of the ordinary \(54\) or \(144\) sections. The corresponding section also needs positive support because its old kinetic is positive. This is a necessary condition in the stated pairing class, not sufficient for closure.

Replay:

    out=$(mktemp)
    python3 scripts/offshell11/p05_full32_paired_metric_highest.py > "$out"
    cmp "$out" docs/11d-offshell-work/P05/p05_full32_paired_metric_highest-20261202.json

Receipt SHA-256: 15d7b5837fd2fc80a710e83c54730a140c381a75f22003fa0c66e54184483a23.
