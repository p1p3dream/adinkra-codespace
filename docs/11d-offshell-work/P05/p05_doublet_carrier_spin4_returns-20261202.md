# P05: Compact-equivariant returns on the 260-slot quotient

This calculation keeps the actual compressed Euler carrier \(A\) of dimension 260, the generated even sector \(W\) of dimension 278, and the nondegenerate invariant pairing \(G_{\rm inv}\) fixed. The return to the 278-dimensional complement is zero. All statements are on the pinned pure-time section.

## Seed and affine covariance

For each charge \(i\), let \(V_i\colon F_{\rm old}\to W\) be its generated even evaluation and let \(E_i\colon B_{\rm old}\to A\) be its actual compressed form Euler map. Write \(F_i^U\) for the restriction of the old forward arrow to the 32 form inputs. The saved signed antisymmetric table \(C_{ik}=-C_{ki}\) gives the ordered seed on the Euler image:
\[
 P_i^{(0)} E_k\big|_U=-V_i F_k^U+G_{\rm inv}^{-1} C_{ik}.
\]
The archived left inverse of the 256-dimensional Euler image extends this to all 260 inputs. In the checker the seed is stored as \(L_i^{(0)}=G_{\rm inv}P_i^{(0)}\), so no dense inverse of \(G_{\rm inv}\) is needed. The ordered \(C\) contribution remains antisymmetric after the chart extension and cancels in every mixed sum. The checker verifies all 36 seed mixed and 36 seed dual identities on the new pairing before averaging.

For each of the six rotations, the checker descends the raw charge-times-opposite-form-dual generator through the actual quotient. It verifies equivariance of the old forward, compressed Euler and generated even families using the literal old boson and odd quotient generators. There are 48 charge-generator checks in each family. Since the charge generator is real and \(G_{\rm inv}\) invariant, these identities make both return equations covariant under the compact pullback:
\[
 P_i E_j+P_j E_i=-V_i F_j-V_j F_i,\qquad
 P_i^\dagger G_{\rm inv}V_j+P_j^\dagger G_{\rm inv}V_i=0.
\]
In the diagonal dual check a common factor of two is omitted.

## Exact projection and verification

The checker decomposes charge, \(A\), and \(W\) into highest-weight bases for the two commuting \(\mathfrak{sl}_2\)'s. It forms the tensor-product chart on \(Q\otimes A\) by small Clebsch blocks, without factoring a dense 2080-dimensional change of basis. For each matching pair of irreps the compact average replaces the return by the identity on the irrep tensored with the normalized trace over weight vectors. It removes all maps between inequivalent irreps. The lowered implementation divides each trace entry by the known irrep-metric norm and inverts only the five multiplicity Gram blocks.

The resulting eight \(278\times260\) matrices satisfy all six infinitesimal intertwiner identities (48 charge-generator blocks), all 36 mixed sums, and all 36 raw \(260\times80\) old-fermion-to-dual equations with the new \(G_{\rm inv}\). The dual test checks 748,800 cells, including the four carrier dimensions outside the Euler image.

## Active-to-dual baseline

The zero-complement baseline fails the charge-0 diagonal active-to-dual square. The actual `(9,9)` entry of `P_0† G_inv P_0` in zero-based quotient coordinates is negative and nonzero (approximately -5.694851); the exact rational is in the receipt.

This tests only the compact average of this seed with zero complement return. No other equivariant \(W\) return or nonzero complement return is excluded. No tilt, new Gram fit, or other closure blocks were tested.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_returns.py) · [Exact receipt](p05_doublet_carrier_spin4_returns-20261202.json) · [Pinned return matrices](p05_doublet_carrier_spin4_returns_matrix-20261202.json.gz).
