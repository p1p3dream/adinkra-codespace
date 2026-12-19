# P05: Universal graph-radical equations are consistent on the whole \(TN\) family

The two universal radical rows do **not** give a family-wide obstruction. Their equations, including the fixed spectator traces, are exactly consistent on both tensor sides when the invisible-visible bilinears are relaxed within the actual \(TN\) span. No visible \(Y\) was chosen or sampled to reach this decision.

## Parameterization and exact elimination

Let \(F=TN\) be the certified \(20\times6\) visible embedding, and write \(U=FY\) with \(Y\) a complex \(6\times2\) factor. With invisible rows \(V\), the invisible-visible part of the PSD lift is
\[
 VU^\dagger = K F^\dagger,\qquad K=VY^\dagger.
\]
For this linear screen take \(K\) as free complex \(4\times6\), sharing every coefficient wherever it reappears and imposing the conjugate entries on the visible-invisible part. The \((1,3)\) and \((3,1)\) transfers use disjoint pairs of invisible rows. Neither invisible swap parity nor a chiral rank cap is imposed. The actual PSD lift must eventually satisfy \(K=VY^\dagger\), equivalently \(K\ker(Y^\dagger)=0\) for rank-two \(Y\).

On each tensor side \(Y_{\rm cross}\) is the \(16\times14\) cross rectangle. Write \(L=[I;B_0S_0^{-1}]\) for the fixed graph. The two universal radical rows are exactly \([-B_0S_0^{-1},I_2]\), so their condition is
\[
 [-B_0S_0^{-1},I_2]Y_{\rm cross}=0 .
\]
The checker uses the literal cross coefficients, the 144 real coordinates of one Hermitian chiral block, and the 24 real coordinates from its applicable two rows of \(K\). It adds the fixed chiral spectator trace equations before elimination.

Each real system has shape \(88\times168\). Its coefficient and augmented ranks are both **48**. The pivots are all chiral, so the 24 relaxed invisible coordinates on each side remain free. The affine solution is exported exactly and verified by substitution. There are 120 free real coordinates per side, of which 56 affect the top \(14\times14\) rectangle \(Z\). Both the full affine map and a 56-column image basis are archived. The full map, not just its image basis, should be retained when imposing \(K=VY^\dagger\) or further chiral conditions.

## What the remaining five radical directions require

For each side and Kraus channel \(a=0,1,2\), define \(R_a=(K_a F)^\dagger S_0^{-1}\). Its literal \(6\times14\) matrix is archived. After the graph elimination \(Y_{\rm cross}=LZ\), and the principal detector kernel is \(S_0^{-1}[K_0 FY,K_1 FY,K_2 FY]\ker C\), where the core \(C\) is zero on the outer four coordinates and equals \(zz^\dagger\) on the two middle ones.

The remaining annihilation equations are therefore
\[
 Y^\dagger R_0 Z=0,\qquad Y^\dagger R_2 Z=0,\qquad
 z_\perp^\dagger Y^\dagger R_1 Z=0,
 \qquad z_\perp=(-\overline{z_2},\overline{z_1})^{\mathsf T}.
\]
These are five complex rows on all 14 columns for each tensor side. They must be imposed with the **same** \(Y,z\) in the 20 core quadratics, and with the respective affine \(Z\)'s. The two side rectangles are not set equal. That remaining system was not solved here, and this pass is not a PSD lift, a bottom Schur pass, or a complement realization.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_graph_family.py) · [Exact receipt](p05_doublet_carrier_spin4_complement_graph_family-20261202.json) · [Eliminated maps and radical coefficients](p05_doublet_carrier_spin4_complement_graph_family_matrix-20261202.json).
