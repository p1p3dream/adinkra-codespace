# P05: fixed same-host pairings do not detect the supported star radical

This test addresses only the remaining compensated active-to-dual Gram. Keep the saved \(C,G\) fixed and \(q_{ik}=-q_{ki}\) as in the [star inertia test](p05_doublet_uncontracted_active_dual_star-20261202.md). There is no new solve or check of the old-fermion-to-dual block.

For the charge-0 star, write \(A=[Y_{0k}]^\dagger G^{-1}[Y_{0k}]\) and \(N=\ker A\), of dimension 62. A minimal-rank star realization would kill \(N\). If a radical vector can be paired nontrivially with an outside edge using only entries fixed by the diagonal equations, that realization is excluded, independently of all four-charge completion parameters.

For an outside edge \(ij\), the star entries on \(0i\) and \(0j\) are both fixed by sharing a host charge. Their pairings against the outside column are
\[
 \begin{pmatrix}
 -Y_{i0}^\dagger G^{-1}Y_{ij}\\
 \phantom{-}Y_{j0}^\dagger G^{-1}Y_{ji}
 \end{pmatrix}.
\]
The signs follow from \(q_{0i}=-q_{i0}\) and \(q_{ij}=-q_{ji}\). The checker substitutes exact \(G^{-1}\) actions and computes the radical vectors supported on these two slots. It also tests each single slot against all six outside edges incident to it.

All **seven single-slot and 21 two-slot** exact detection ranks are zero. The largest radical support dimensions tested were 14 on one slot and 30 on two slots. None of these completion-independent pairings forces a radical vector to survive. This hands the same rank interval \([162,214]\) back to the actual charge-0 factorization. It does not show a rank-162 realization exists: disjoint-edge pairings, and simultaneous cancellations among them, are not decided by this test.

The concrete blocker remains one \(62\times672\) cross matrix of rank at most 52, followed by the full Schur complement of signature budget \((64,52)\). Intersecting-edge entries alone did not resolve it.

[Checker](../../../scripts/offshell11/p05_doublet_uncontracted_active_dual_star_kernel.py) · [Exact receipt](p05_doublet_uncontracted_active_dual_star_kernel-20261202.json).
