# Full rank-one normal chart: sparse saturation input and measured blocker

> **Superseded amplitude-coupled traces:** the historical emitter in this note used separate left/right amplitude factors against a common deviation factor. See the [corrected literal chart](p05_doublet_carrier_rank4_both_two_nonpure_rank1_quadratic-20261202.md). The projected rank equations are unaffected; do not use historical amplitude-coupled results as tests of physical reciprocity.

This is the selected regular rank-one chart with **all six normal coordinates free**, not a fixed-normal cut. No axis, paired-target or metric calculations enter. The archived exact presentation has 55 generators in 49 variables over \(\mathbb Q(i)\), maximum degree five, 2,679 terms total and at most 257 terms in one generator. It bypasses the previous failure to materialize the joined graph adjugate in the normal quotient.

## Exact localization and why the lift does not enlarge the locus

Retain the two profile determinants and link eight response variables to the literal first adjugate rows, with their first coordinates inverted. Write \(T G=I_4\) with sixteen entries of \(G\) instead of reducing the expanded adjugate. For a square matrix, that relation makes \(\det T\) a unit and forces \(G=T^{-1}\), including over the localized coefficient ring. The actual deviation columns \(D\) and actual amplitude directions \(\Lambda_L,\Lambda_R\) then use the common unit scale \(z_L z_R\), without the extra \(\det T\) of the earlier cleared model.

Use the same four rows \(P=(5,6,9,10)\) of \(B\). Their matrix is two copies, up to permutations, of the same two-square \(M\). Invert \(\det M\). Recover the second deviation's pivot solution and its first projected output by

\[
  B_P v_R=-D_{P,R}, \qquad Y'=D_{1,R}+B_{1,:}v_R.
\]

Invert \(Y'\). This is the previous pivot \(R_{1,R}\) divided by the unit \(\det(M)\det(T)\); introducing \(v_R\) avoids expanding the 8,961-term expanded localization equation. With \(t_L=1\), the full incidence and amplitude equations are

\[
 B u+D(1,\rho)^\top=0,\qquad
 u=\omega(\rho\Lambda_L,\Lambda_R)^\top.
\]

The four pivot equations solve \(u\) uniquely for any \(\rho\). Then row 1 solves \(\rho=-Y'_L/Y'\), and the first amplitude coordinate solves \(\omega=u_1/(\rho\Lambda_{L,1})\). The remaining projected and amplitude equations are all retained. Separate equations for inverse variables turn the nine factors
\(h_{L,1},h_{R,1},z_L,z_R,\det M,Y',\Lambda_{L,1},\rho,\omega\)
into units. These include the previous pivots \(X,K_1,U_1\) up to units on the incidence, and \(\rho\omega\ne0\). Every additional variable is unique on that localization. Thus the sparse ideal presents the same saturated rank-one chart, rather than a relaxed offset problem. The omitted projected-rank-zero, rank-drop and both-amplitude-zero cases remain separate.

## What now blocks the calculation

The literal exact input assembles and replays. The first unfinished operation is now the Gröbner basis of the **already localized** 55-generator ideal, rather than a symbolic join or an unimplemented saturation. The exact run reached degree-five critical-pair processing with no returned basis. A split-prime diagnostic of the same full system reached a batch of 10,000 rows with "Irred Mon" = 102,236 and "red Mon" = 116,459, again before returning a basis. This diagnostic is evidence of elimination fill-in, not a result about the characteristic-zero locus. No unit, dimension or surviving point is asserted.

[Exact input and optional solver](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_rank1_sparse.py) · [Input size receipt](p05_doublet_carrier_rank4_both_two_nonpure_rank1_sparse-20261202.json).
