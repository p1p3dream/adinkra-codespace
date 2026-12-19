# The null rotations do not preserve the distinguished physical lift

**Result.** The actual null-rotation class is nonzero. In the count-two Spin(9) vector multiplicity of the Cartan complex, adjoining the literal connecting cycle to the genuine degree-one boundaries raises the rank from \(8\) to \(9\). The distinguished physical wave is a simple submodule for the null supersymmetry algebra, by the [radical calculation](p05_full32_cartan_literal_radical_class-20261203.md), but it is not preserved by the full Lorentz little group. This result is at nonzero null momentum and does not claim an off-shell obstruction.

## Operators, boost, and the active corner

In the archived spinor coordinates, \(0,\dots,15\) are radical and \(16,\dots,31\) are active. The nine nilpotent two-forms are the Clifford words \((0,1)\) and \((1,i)\) for \(i=2,3,4,5,7,8,9,10\). As matrices \(T\) on numerical spinors they send the active half to the radical half and annihilate the radical half. They commute with the pinned null Clifford slash (word \(1\)), and with one another. The checker verifies that they form the compact vector under commutators with the compact generators. On cochains their polynomial vector field is \(\lambda_{a,i}T_{ji}\partial_{\lambda_{r,j}}\). The theta part replaces a radical theta by an active theta. Both terms lower radical count by one, hence increase the cochain boost by two in the convention active \(+1\), radical \(-1\). The Cartan calculation must therefore use count two starting from the physical count-three lift.

Use \(h_{i,15-i}=h_i\) for the normalized active pairing, with the pinned bilinear equal to \(-2h\). In full active theta coordinates write
\[
 S_i=\partial_{\theta_{a,i}}+h_{ij}\theta_{a,j},
 \qquad D_i=\partial_{\theta_{a,i}}-h_{ij}\theta_{a,j},
 \qquad R_j=\partial_{\theta_{r,j}}.
\]
Thus \(\theta_{a,i}=\tfrac12 h^{ik}(S_k-D_k)\). With the sign of the polynomial vector field used above, the uncorrected operator \(N_T\) has \([N_T,S_\ell]=-\sum_jT_{j\ell}R_j\), rather than zero as a cochain operator. Subtract the left-active term \(\tfrac12 T_{ji}h^{ik}S_kR_j\) and retain
\[
 \widetilde N_T =
 \sum_{j,i}T_{ji}\lambda_{a,i}\partial_{\lambda_{r,j}}
 -\frac12 \sum_{j,i,k}T_{ji}h^{ik}D_kR_j .
\]
This operator commutes with the active spacetime charges and is valid in the active-Clifford multiplicity. The removed term acts trivially on the physical ideal cohomology class because the radical action there was proved exact, and the active charges preserve boundaries. The replay verifies the right-Clifford bracket coefficients against all sixteen active directions for all nine words. In particular it uses \(\{D_k,D_\ell\}=-2h_{k\ell}\) and reports the same \(-T_{j\ell} R_j\) commutator for the right correction against \(D_\ell\). This cancels the commutator of the lambda vector field with the full null differential.

## Literal connecting cycle

Reuse the archived nonexact gravitational representative \(X\) and the verified Cartan gauge cochain \(b\) with \(db=\pi X\). Evaluate the polynomial vector fields on the dense orbits: at each representative point, express the tangent \(T\lambda\) in the compact plus bidegree tangent directions and apply that exact Lie action to the genuine cochain value. Use the retained right-Clifford term separately. The calculation checks that this operation commutes with restriction on \(X\), and that \(d\widetilde N b=\pi\widetilde N X\).

Solve \(dw=\widetilde N X\) **on the gravitational cone**. At its dense orbit point the stabilizer and square-zero root bounds reconstruct exactly the global degree-two vector cochain bidegrees \(13,10,2\), independently verified by the character formula. Form the actual Cartan cycle
\[
 z_{\rm rot}=\pi w-\widetilde N b.
\]
The minus sign follows because the rotation is even and commutes with \(d\). All 524 supported coefficients of this cycle are retained, and \(dz_{\rm rot}=0\) is verified. If \(Y=X-dt\) is an ideal lift with \(\pi t=b\), then \(\widetilde N Y=d(w-\widetilde N t)\); the connecting homomorphism sends the class of \(z_{\rm rot}\) to the class of \(\widetilde N Y\).

The nine global degree-one vector cochains, of bidegrees \(6,3\), have boundary rank \(8\) over \(\mathbb Q\). They were reconstructed on the dense Cartan orbit using exact stabilizer equations and the independent compact counts \(1,9,15,6,0\). Adjoining this particular cycle gives a \(9\times9\) minor of determinant \(20113481468710307758080\). Gravitational \(H^2\) is zero in the channel, so the connecting class is nonzero in the ideal. The result tests the literal null-rotation action, not merely the existence of an obstruction space.

[Replay checker](../../../scripts/offshell11/p05_full32_cartan_null_rotation_obstruction.py) and [exact receipt](p05_full32_cartan_null_rotation_obstruction-20261203.json).
