# P05: compensated first-factor freedom in the constant active-to-dual block

Keep the saved antisymmetric dual correction and the saved Hermitian \(G\). The checks here concern the degree-zero active-to-dual auxiliary block at pure time, not the already closed leading old-fermion-to-dual block. No new Gram or second-factor-only fit was performed.

## What the free change preserves

Let \(X_{ik}=-V_iF_k^U\), let \(C_{ik}\) be the saved antisymmetric correction, and put \(Y_{ik}=GX_{ik}+C_{ik}\). The earlier active returns on the actual form Euler image are \(W_{ik}=(X_{ik},C_{ik})\). Use the same nonsingular auxiliary-even pairing
\[
 H=\begin{pmatrix}G&I\\ I&0\end{pmatrix}.
\]
Allow
\[
 W'_{ik}=(X_{ik}+U_{ik}, C_{ik}-GU_{ik}), \qquad U_{ik}=-U_{ki}.
\]
The symmetric form mixed sums and the contraction against \((V_j,0)\) do not change: \(H(W'_{ik}-W_{ik})=(0,U_{ik})\). The constant square requires \((W'_{il})^\dagger H W'_{ik}=0\) for all detector slots \(l,k\); polarization requires the \(i,j\)-symmetrized version. Extending each slot by the old constant left inverse reduces the raw block condition to exactly these image products.

## One explicit change and the test for linear invariants

For \(i<k\) choose \(U_{ik}=V_iF_k^U\), and choose its antisymmetric counterpart on the reversed slot. The \(i<k\) updated slots then lie entirely in the second factor. This clears all 64 same-input-slot products for the eight diagonal squares, including the previously measured \(-24\). The *entire* charge-0 square vanishes, but charge 1 already fails a cross-slot cell: detectors \(l=0,k=2\), form coordinates \((0,2)\), give \(862i/9\). This is a failure of this one explicit \(U\). It is not a failure of all compensated choices.

A stronger check allows every change to the slot Gram that could follow from an arbitrary \(U\), and then relaxes that change to an arbitrary matrix over oriented edge pairs. The fixed symmetric sum \(W_{ik}+W_{ki}\) has zero second factor, so it is orthogonal to every \((U,-GU)\). Thus the change in the slot Gram is antisymmetric separately in its left and right edge indices. Treat all \(28^2\) ordered edge-pair matrices as independent in this relaxation and impose the diagonal and polarized Ward constraints.

| Stage | Charge equations checked | Exact rank accumulated | Exact homogeneous dependencies in this stage | Nonzero literal target contractions |
| --- | ---: | ---: | ---: | ---: |
| Diagonal | 512 | 364 | 148 | 0 |
| Polarized | 1,792 | 714 | 1,442 | 0 |

Every dependency is checked against the actual paired form matrices; this is not a finite-field consistency inference. Thus no linear edge-Gram contradiction includes all free \(U\) in this setup. The block with an actual common \(U\) is still undecided. In particular, the relaxation does not make the Gram of the changes arbitrary in the original field space.

## Exact remaining factorization, and independent roster exclusion

The saved Hermitian \(G\) has exact rank 278. Completing the square writes the actual updated Gram as
\[
 (W'_{il})^\dagger H W'_{jk}
  =Y_{il}^\dagger G^{-1}Y_{jk}-q_{il}^\dagger G q_{jk},
 \qquad q_{ik}=U_{ik}-G^{-1}C_{ik}.
\]
Thus an actual simultaneous solution must realize the linear target by a *single* Gram \(q^\dagger Gq\) on the \(28\cdot32=896\) edge/form coordinates, with rank at most 278 and inertia compatible with \(G\). The homogeneous freedom of the linear map on edge Grams is the totally alternating four-charge tensor: the pair-edge antisymmetries and the host-index antisymmetry generate all sign transpositions. It has \(\binom84=70\) charge slots per form matrix. The exact linear check above does not do this rank- and pairing-constrained Hermitian factorization. No nonlinear fit or roster change was started.

The stated fixed roster is nonetheless excluded independently of that unresolved block. The actual old pure-time quotient is \(44|80\). The proposed auxiliary bosons have \(2\cdot278=556\) coordinates, and the two raw active/dual odd slots have \(2\cdot8\cdot44=704\). If all these algebraically paired slots survive, the full quotient is \(600|784\). At nonzero pure time a charge with \(Q_i^2=4t I\) is invertible and switches parity, requiring equal even and odd dimensions. The mismatch of 184 is decisive for **full strict closure on this fixed roster**. It is not an invariant obstruction to the isolated constant block, and does not justify padding or deleting slots without a new gauge/kinetic mechanism.

[Invariant checker](../../../scripts/offshell11/p05_doublet_uncontracted_active_dual_invariant.py), [compensated change checker](../../../scripts/offshell11/p05_doublet_uncontracted_active_dual_triangular.py), [linear receipt](p05_doublet_uncontracted_active_dual_invariant-20261202.json), and [triangular receipt](p05_doublet_uncontracted_active_dual_triangular-20261202.json).
