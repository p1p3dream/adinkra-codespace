# P05: Exact complement Gram on the fixed 260-slot return family

The linear Spin(4)-invariant complement Gram equations are **consistent** for the certified pure-time \(W\) return family, including zero blocks on \((1,5)\) and \((5,1)\). The explicit witness has rank **902** and inertia **\((443,459,26)\)** on the 928-dimensional universal source. This witness does not fit any 278-dimensional complement roster. That is a statement about this witness, not an exclusion of other members of the affine Gram family.

## Universal source and descent

In the actual quotient \(A\), split the 256-dimensional Euler image \(I=Q\otimes U\) off by a compact-invariant complement \(L\) of dimension four. Here \(Q\) is the eight-charge space and \(U\) the 32 form inputs. If \(J_A\) is the inverse Hermitian metric induced from the raw charge-times-form-dual carrier, take \(L=J_A\ker I^\dagger\). The checker constructs this chart and verifies its compact transport on the actual quotient.

The homogeneous mixed condition forces every complement return to factor through
\[
 T=(\Lambda^2Q\otimes U)\oplus (Q\otimes L).
\]
Let \(h_i:A\to T\) be the corresponding map for charge \(i\). If \(E_l u\) is an Euler input, \(h_i E_l u=(e_i\wedge e_l)\otimes u\); on \(L\), \(h_i z=e_i\otimes z\).

Let \(f_i,b_i\) be the old forward and reverse maps, with pinned Hermitian kinetic pairings \(K_F,K_B\) and \(K_B b_i=f_i^\dagger K_F\). Define \(F_*\colon A\to F_{\rm old}\) by \(F_* E_k u=f_k|_U u\) and \(F_*|_L=0\). The shifted maps
\[
 \Delta_i=P_i+V_i F_*
\]
obey \(\Delta_i E_k+\Delta_k E_i=0\). This identity is checked on all ordered slots. Thus the shifted maps assemble into one compact intertwiner \(\Delta:T\to W\).

## One common Hermitian witness for all charges

Write \(\operatorname{Pol}_{ij}(B)=h_i^\dagger B h_j+h_j^\dagger B h_i\), including a common factor of two on the diagonal. The already verified \(P_i^\dagger G V_j+P_j^\dagger G V_i=0\) identities give
\[
 \operatorname{Pol}_{ij}(-\Delta^\dagger G\Delta)
 =-P_i^\dagger G P_j-P_j^\dagger G P_i
 -F_*^\dagger K_F(f_i b_j+f_j b_i-8\delta_{ij})F_*.
\]
An explicit old-symbol term on the exterior part of \(T\) cancels the last term. Put \(D_{il}=b_i f_l-4\delta_{il}\). The literal old boson identities give \(D_{il}=-D_{li}\); adjoints are relative to \(K_B\). Define
\[
\begin{split}
 L_{il,jk}&=\delta_{ij}D_{lk}-\delta_{ik}D_{lj}-\delta_{lj}D_{ik}
                +\delta_{lk}D_{ij},\\
 (B_{\rm old})_{il,jk}&=
 \left[D_{il}^\dagger K_B D_{jk}-4K_B L_{il,jk}
 -16K_B(\delta_{ij}\delta_{lk}-\delta_{ik}\delta_{lj})\right]\big|_{U\times U}.
\end{split}
\]
It is zero on or against \(Q\otimes L\). To check its polarization on \(E_l u,E_k v\), expand \(D_{il}\) and use \(K_B b_i=f_i^\dagger K_F\). The two product terms give \(K_B(b_l f_i)(b_j f_k)+K_B(b_l f_j)(b_i f_k)\), and the remaining terms give \(-8\delta_{ij}K_B b_l f_k\). This proves
\(\operatorname{Pol}_{ij}(B_{\rm old})=F_*^\dagger K_F(f_i b_j+f_j b_i-8\delta_{ij})F_*\)
on all Euler input pairs. On all pairs with an \(L\) input both sides vanish. Thus the proof covers all 36 brackets on the full 260-slot input, without materializing the dense constraint system.

The compact factors in this formula are literal old quotient data. The separate old-factor receipt verifies invariance of both pairings and covariance of both arrow families under all six rotations.

### Removing the two forbidden isotypes

The only forbidden blocks are highest weights \((4,0)\) and \((0,4)\), written \((5,1)\) and \((1,5)\) in dimension labels. Each top comes from the unique spin-one factor in the exterior square of one real four-dimensional chiral charge plane, tensored with the corresponding spin-one form sector. Each has multiplicity two. The shifted map \(\Delta\) vanishes on these two isotypes since \(W\) contains neither; its vanishing on their exact highest-weight spaces is checked directly.

For each chirality take the invariant volume tensor \(\epsilon\) on its real four-plane. The kernel correction \(\epsilon_{iljk}M_U\), with \(M_U\) a Hermitian invariant form on the corresponding form isotype, contributes zero to every \(\operatorname{Pol}_{ij}\) by antisymmetry under \(i\leftrightarrow j\). The checker evaluates the nonzero volume factor on the chosen exterior highest vector and sets the \(2\times2\) form multiplicity block to cancel the forbidden block of \(B_{\rm old}\). The two chiral corrections are independent. The final witness
\[
 B=B_{\rm old}-\Delta^\dagger G\Delta+\epsilon_+\otimes M_+ + \epsilon_-\otimes M_-
\]
has both forbidden blocks identically zero and solves the same polarization equations.

## Exact isotype capacities

The table uses Spin(4) dimension labels and gives signatures on the multiplicity space. The capacity columns count copies in the candidate \(Z\); a rank exceeding the capacity rules out realization of this \(B\), independent of the chosen complement signature.

| Isotype | Multiplicity inertia | Witness rank | \(Z_0\) | \(Z_1\) | \(Z_2\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| \((1,1)\) | \((25,23,0)\) | 48 | 21 | 12 | 3 |
| \((1,3)\) | \((19,16,1)\) | 35 | 9 | 12 | 15 |
| \((1,5)\) | \((0,0,2)\) | 0 | 0 | 0 | 0 |
| \((2,2)\) | \((42,26,0)\) | 68 | 19 | 19 | 19 |
| \((2,4)\) | \((4,8,0)\) | 12 | 4 | 4 | 4 |
| \((3,1)\) | \((19,16,1)\) | 35 | 9 | 12 | 15 |
| \((3,3)\) | \((8,12,0)\) | 20 | 7 | 6 | 5 |
| \((4,2)\) | \((4,8,0)\) | 12 | 4 | 4 | 4 |
| \((5,1)\) | \((0,0,2)\) | 0 | 0 | 0 | 0 |

The witness exceeds **all three** rosters in **all seven** allowed isotypes. A remaining question is whether the homogeneous polarization kernel permits a different invariant form of sufficiently low rank and suitable signature. No such lower-rank witness, universal rank bound, tilt, or off-shell closure is claimed.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_gram.py) · [Exact receipt](p05_doublet_carrier_spin4_complement_gram-20261202.json) · [Isotype matrices and volume corrections](p05_doublet_carrier_spin4_complement_gram_matrix-20261202.json) · [Old-factor covariance](p05_doublet_carrier_spin4_complement_gram_covariance-20261202.json).
