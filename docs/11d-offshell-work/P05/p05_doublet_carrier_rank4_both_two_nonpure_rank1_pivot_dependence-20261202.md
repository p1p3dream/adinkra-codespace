# Fixed-left pivot dependence and right-normal infinity

**Result.** For \(n_L=(1,2,6,10)\), there is no nonzero-product scale line in the literal H and pinned-profile system, independent of the original affine pivot choices. The previously discarded affine factors and right-normal infinity have been reconstructed. This does not solve the variable-left chart, impose field equations, or make a statement about any metric completion.

## Why the finite support still covers a changed pivot

Write \(d=\det M\) for the two-square amplitude coefficient in the old rows \(I=(5,6,9,10)\). The four-row block \(U\) is two identical copies after paired permutations and \(\det U=d^2\). Set \(A=-dU^{-1}V\) by its polynomial two-square adjugate formula. For each of rows \(j=2,3\), the old projected numerator is
\[
 f_j=-\det [B\;D]_{I,1,j}.
\]
Indeed the cleared residual rows are \(d Z+W A\). The Schur block determinant gives the identity on \(d\ne0\), and the checker verifies the polynomial identity, so no old amplitude-block pivot is required for its necessity.

There are also two earlier clearings. The literal joined solve reads \(TQ=Y_R-Y_L\). Multiplication by \(\operatorname{adj}T\) gives \(\operatorname{adj}T(Y_R-Y_L)=\det(T)Q\), even when \(T\) is singular. The raw H and pinned-normal columns use this cleared graph solution. In the active-left amplitude column, \(T\operatorname{adj}T=\det(T)I\) rewrites the H part using the opposite graph block; in the normals, the canonical own-response term vanishes by the literal profile equation. The right amplitude has the analogous cancellation with the signed right block. Thus the old raw \([B\;D]\) must have a kernel for any admissible nonzero scale vector, without dividing by a joined-graph pivot.

Where an old adjugate row is nonzero it spans the same response line as any new row. Rescaling the two responses rescales generator rows and coefficient columns by units, and the deviation normalization is likewise a column rescaling on the overlap. If an old adjugate row is zero, two rows of the old \(T\) vanish, so its adjugate and all raw deviation columns vanish. If the old first deviation component is zero, at least one old raw deviation column is zero by the common clearing. In both cases the necessary old minors vanish automatically. Thus the entire affine rank-one search, including changed pivots, must be supported on the already derived norm of \(f_2\). The rank-four exclusions below do not themselves assume rank-one projected correction.

## Affine support, exact reconstructions

Use the six factors of the finite algebra from receipt 1ce3faf3. The degree-34 factor remains excluded by the **pivot-independent** raw row-3 minor. Separately the six named profile, deviation, graph, and amplitude-block pivot quotient lengths there are zero at split prime 1009 in the same finite free ambient algebra. This certifies those pivots are units on the characteristic-zero row-2 quotient, so no genuine profile or joined-graph rank drop is hidden there.

On the other five factors, solve for the literal response lines and use the first nonzero component of each deviation:

| Derived support | Exact points | Recovered adjugate rows L,R | Recovered deviation pivots L,R | Literal 12-by-4 rank |
|---|---:|---|---|---:|
| \(y_3=-242/6371\) | 1 | 3,3 | 1,1 | 4 |
| \(y_3=-7054092/3645659\) | 1 | 4,4 | 1,1 | 4 |
| Quartic with right first adjugate row zero | 4 | 1,2 | 1,1 | 4 |
| Quartic with left first adjugate row zero | 4 | 2,1 | 1,1 | 4 |
| \(y_3=0\) profile block | 4 | 1,1 | 1,2 | 4 |

The table's quartics are identified by their modulus hashes in the receipt; the first-column response rows are recomputed, not divided by an old zero cofactor. All recovered profile ranks are \((3,3)\), joined graph rank is four, and the relaxed amplitude matrix has rank four. In particular, on the first linear block the old rows \(5,6,9,10\) amplitude pivot has rank two but the amplitude matrix still has rank four. This is a choice-of-pivot failure, not a true rank drop. Each of the 14 recovered affine points has a nonzero literal four-square minor (rows 1 through 4). No reciprocity or target lift can occur because the full pretarget scale matrix has no kernel.

## Right-normal infinity, separately

The affine norm does not cover \(y_0=0\). In the projective patch \(y_3=1\), the two literal right-normal profile conics give a separate length-four triangular algebra. The two profiles again have rank three, the actual joined graph has rank four, and the literal scale matrix has rank four (rows 1 through 4 give a nonzero minor). The remaining infinity patch \(y_3=0\) is empty: in \(y_1=1\) the projected profile equations have gcd one, and the remaining projective coordinate axis fails the profiles.

There are no remaining true rank-drop cases on these exact supports, no scale survivors, and no target rows were needed. No new \(y_3\) samples or six-variable jobs were run.

[Replay](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rank1_pivot_dependence.py) · [Receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank1_pivot_dependence-20261202.json).
