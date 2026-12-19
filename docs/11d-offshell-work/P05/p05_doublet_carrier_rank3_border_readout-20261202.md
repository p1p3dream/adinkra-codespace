# P05: Pivot-free cross compatibility and exterior Schur readout

The nine-probe metric readout supplies the only candidate inverse metric \(X\) on a saturated side. The new check reuses it, verifies the full compressed identity, and uses the same \(X\) for both literal square caps. The fixed exterior pair and the remaining cross equations can then be tested without selecting nine principal rows of the square.

With \(V,L,S_0\) in the graph-subtracted coordinates, define
\[
 E=\operatorname{diag}(X/4,X/2,X/4),\quad
 W=L^\dagger(LL^\dagger)^{-1},\quad
 \Pi=I-WL,\quad C=E-V^\dagger S_0^{-1}V.
\]
Here \(L\) has rank two and saturation gives \(\Pi C\Pi=0\). For a block of cross columns \(\binom{b}{d}\), compatibility with the square image is exactly
\[
 \Pi\big(V^\dagger S_0^{-1}b-CWd\big)=0 .
\]
On compatibility, the induced Schur pairing is
\[
 (b+VWd)^\dagger S_0^{-1}(b+VWd)-d^\dagger W^\dagger E Wd .
\]
In particular the two exterior columns must give the actual fixed exterior \(2\times2\) form under this expression, not just two columns in the image.

To see this, augment the square by the nine channels. The unknown auxiliary component \(z\) obeys \(-Lz=d\), so take \(z=-Wd\) after using saturation to check compatibility. The old top equation gives \(x=S_0^{-1}(b+VWd)\) and the remaining row gives \(y=W^\dagger(V^\dagger S_0^{-1}b-CWd)\). These solve the original square equation, and \(b^\dagger x+d^\dagger y\) gives the displayed pairing.

The checker accepts a Gaussian-rational visible factor, rejects failed saturated residuals and partner caps before cross work, and builds the actual 14-column linear compatibility equations on saturated sides. The coefficients use the archived trace-free exterior transfer and the two allowed invisible rows on each side. A unique affine solution is checked against the exterior Schur block and read back into the chiral coordinates. A nonunique family is retained with exact affine exterior directions, not judged at one sample. Partner sides with mismatch rank below two are checked for the square cap only. A full chiral lift, the remaining complementary square, and the shared roster still require additional tests.

If a unique exterior solution passes Schur and has rank-four off-diagonal coordinates, the checker calls the [regular-slice invariant-factor gate](six-chiral-regular-pencil-20261202.md) in the pinned spectator order. Singular pencils and lower off-diagonal ranks are not marked as passes. There is no both-saturated survivor to test, by the [joint rank obstruction](p05_doublet_carrier_rank3_joint_outer_no-20261202.md).

Three exact synthetic controls exercise the positive and both mixed inverse metrics, with nonzero compressed-away core and graph tail. Each reproduces the Schur value from direct square multiplication and rejects an incompatible cross mutation. These controls verify the identities, not a literal rank-three candidate. No known surviving factor was supplied or inferred.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_border_readout.py) · [Exact receipt](p05_doublet_carrier_rank3_border_readout-20261202.json).
