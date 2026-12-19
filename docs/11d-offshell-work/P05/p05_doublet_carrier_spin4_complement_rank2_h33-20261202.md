# P05: Exact reduced rank-two \(H_{33}\) system for the two \(c=0\) tensor detectors

The two literal \(14\times14\) detector problems reduce to one exact rational Schur pencil and its image under a simple charge-copy swap. Several natural rank-two support branches are excluded. The shared rank-two system in the remaining visible sector is **not decided**; no complete detector witness or full complement is claimed.

## Literal congruence factors and the shared cores

For each tensor detector \(d\), the checker exactly factors the negative of the transfer Choi matrix:
\[
 -\Psi_d(H)=4K_{d0}HK_{d0}^\dagger+
             2K_{d1}HK_{d1}^\dagger+
             4K_{d2}HK_{d2}^\dagger.
\]
This uses positive Gaussian-rational outer-product pivots \(4,2,4\), with zero Choi residual, and does not require square roots. The baseline \(S_{0d}\) is nonsingular with inertia \((9,5,0)\). For \(H=UJU^\dagger\) of rank two, put \(V_d=[K_{d0}U,K_{d1}U,K_{d2}U]\) and \(M=\operatorname{diag}(4J,2J,4J)\). The desired cap nine is equivalent to
\[
 \operatorname{rank} C_d(U,J)\le1,\qquad
 C_d=M^{-1}-V_d^\dagger S_{0d}^{-1}V_d .
\]
Both cores must use the **same** \(U,J\). The literal \(K\)'s, baseline inverses and all nine coefficient matrices \(K_{da}^\dagger S_{0d}^{-1}K_{db}\) for each detector are archived.

The indices \(0,1,18,19\) of \(H\) are invisible in both detectors. The visible block must still have rank two: visible rank at most one yields update rank at most three, which cannot produce nullity five. The visible coordinates are four copies \(A,B,C,D\) of a four-dimensional form-flavor space. Let \(\tau\) exchange \(A,D\) and fix \(B,C\); let \(R\) exchange the first two four-row detector groups and fix all other rows. The checker verifies
\[
 S_{0R}=R S_{0L}R^\dagger,\qquad
 (K_{R0},K_{R1},K_{R2})=(R K_{L2}\tau,-R K_{L1}\tau,R K_{L0}\tau).
\]
Thus one must solve the first detector for \(H\) and \(\tau H\tau^\dagger\). They are the same equation if \(H\) commutes with \(\tau\), but not in general.

## Signature preflight

If \(H\) has indices \(p,n\), and a detector core has nonzero indices \(a,b\), Schur congruence gives detector indices \(9+a-3p,\ 5+b-3n\). The checker intersects these inequalities with the *same* archived \(c=0\) allocations for the two detectors. All three rank-two signatures remain arithmetically possible:

| \(H\) signature \((p,n)\) | Allowed core signatures and coupling |
| --- | --- |
| \((0,2)\) | Both cores must be negative rank one. |
| \((1,1)\) | Zero or either rank-one sign; two nonzero cores cannot have opposite signs in a common allocation. |
| \((2,0)\) | Zero or either rank-one sign; two nonzero cores cannot have opposite signs in a common allocation. |

These are feasibility checks on indices only, not solutions of the core equations.

## Scoped exact obstructions

1. **One shared form-flavor line is insufficient.** In the literal factors, the first 12 output coordinates are three four-dimensional flavor groups, acted on by scalar multiples of identity from every copy slot. The final two coordinates use scalar multiples of projection to the first two flavors. If all four slots of the visible range of \(H\) lie on one common flavor line, the update lives in at most \(3+1=4\) dimensions. Either detector then has rank at least ten.

2. **Swap-odd \(H\) is impossible at rank two.** In this branch \(\tau H\tau^\dagger=-H\). After the literal detector row swap, the two matrices are \(S_0-X\) and \(S_0+X\), with \(X\) the same signed update. Their nullspaces intersect trivially because \(S_0\) is invertible, and both lie in \(S_0^{-1}\operatorname{im}X\). Two nullities of at least five would require \(\operatorname{rank}X\ge10\), while the three congruences give \(\operatorname{rank}X\le6\). The same argument would require rank at least four for a swap-odd \(H\); it gives no bound of that kind for general \(H\).

3. **A visible range entirely in the minus eigenspace of \(\tau\) cannot use a mixed or negative rank-two signature.** Write a rank-two lift there as \((A,0,0,-A)\). The literal factors split the update into disjoint top-eight and bottom-six groups, with weights \(2J\) on the top and \(8J,8J\) after combining the two bottom channels. A bottom nullity of four would force the bottom core to vanish. Its off-diagonal block would then force the two-plane of \(A\) into the exact two-dimensional inverse cross-block kernel. On that plane the middle and special diagonal Gram blocks have inertias \((1,1)\) and \((2,0)\), so they cannot equal the same inverse middle form. Hence bottom nullity is at most three. The cap requires top nullity two and bottom nullity three. Substituting the top zero-core equality expresses the bottom core as a restriction of a fixed Hermitian 8-dimensional form of inertia \((5,3)\). A four-dimensional restriction of rank one has a three-dimensional isotropic radical; quotienting its orthogonal complement forces the nonzero direction to be positive. Its special principal block is therefore PSD. Adding back the PSD special inverse Gram makes \((8J)^{-1}\) PSD and hence positive definite. This excludes mixed and negative \(J\) in this support branch. The positive branch is not decided.

The remaining visible rank-two Hermitian parameter space has 60 real dimensions before the joint core equations. These two detector tests do not constrain the four invisible coordinates of a rank-two factor, and the full complement would impose further conditions. No global nonlinear scan, higher-rank exclusion, or tilt was performed.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_rank2_h33.py) · [Exact receipt](p05_doublet_carrier_spin4_complement_rank2_h33-20261202.json) · [Literal cores and matrices](p05_doublet_carrier_spin4_complement_rank2_h33_matrix-20261202.json).
