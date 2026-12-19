# P05: a constant covariant quotient preserves the actual form Euler image

The [saved raw return obstruction](p05_doublet_uncontracted_carrier_boost-20261202.md) concerns preserving \(P_i\) on the entire 352-coordinate carrier. The strictly weaker test here preserves only \(P_iE_k\) on the actual pure-time form Euler image. It has an explicit positive answer: a 92-dimensional invariant kernel disjoint from that 256-dimensional image.

## Carrier and kernel by external representation

Use the complexified external \(\operatorname{Spin}(1,4)\) representation on each signed block, with the other sign its conjugate. The old form space has two external two-form flavors, four external vector flavors, and four scalar flavors. The charge space is two copies of the four-dimensional external spinor \(S\). Using \(S\otimes V=S\oplus R_{16}\) and \(S\otimes\Lambda^2V=S\oplus R_{16}\oplus R_{20}\) gives:

| Module | \(S\) (4) | \(R_{16}\) | \(R_{20}\) | Dimension |
| --- | ---: | ---: | ---: | ---: |
| Raw charge-times-form-dual carrier | 20 | 12 | 4 | 352 |
| Chosen kernel \(N\) | 7 | 4 | 0 | 92 |
| Quotient | 13 | 8 | 4 | 260 |

Here \(R_{16}\) is the gamma-traceless vector-spinor. The three highest weights in the tensor product with \(\Lambda^2 V\) are those of \(S\), the gamma-traceless vector-spinor, and the 20-dimensional symmetric cube of \(S\).

The receipt gives the kernel and quotient **in the actual raw Euler-dual coordinates**. Before the old Lorentz form pairing identifies the form and opposite dual coordinates, the kernel is built as follows:

* In the external vector flavors, take seven gamma-trace spinor copies \(s\mapsto(\Gamma_a s)_a\): both charge spinors in three flavors and one in the fourth.
* In both external two-form flavors, take every gamma-traceless vector-spinor via \(\psi\mapsto(\Gamma_a\psi_b-\Gamma_b\psi_a)_{a<b}\). These give four 16-dimensional copies.

On vector traces the time-component map is injective because \(\Gamma_0\) is invertible. On the tensor lifts, zero time components imply \(\psi_a=\Gamma_0^{-1}\Gamma_a\psi_0\) for spatial \(a\); gamma-tracelessness then gives \(-3\Gamma^0\psi_0=0\). Hence those lifts are also injective into time components. The two families live in different old form sectors. This explains why \(N\) can avoid the time-gauge Euler image without being an arbitrary time-axis deletion.

The checker verifies the actual claim by forming \(I=\operatorname{im}(1_8\otimes K_C(e_0))\) and testing the 92 kernel and 256 image columns together. The joined rank is 348 at both split primes, proving \(N\cap I=0\) in characteristic zero. All ten external Lie-algebra generators preserve \(N\), using the charge spin generator and the negative transpose on the opposite form dual. No internal flavor invariance beyond the stated signed sector is imposed.

## Projection, image returns, and raw dual Ward identity

Let \(\pi_+\) be the displayed constant \(260\times352\) quotient with kernel \(N\), and \(\pi_-=\bar\pi_+\). The dual inclusion is \(j_\pm=\pi_{\mp}^{\mathsf T}\). The saved paired odd evaluation form descends on the compressed active/dual pair with the same active/dual signs.

Since \(\pi|_I\) is injective, the receipt supplies a constant pure-time section \(J\) such that
\[
 J\,\pi E=E,
\]
where the columns of \(E\) span \(I\). Set the new pure-time return to \(P'_i=P_iJ\). This preserves **every** prescribed \(P_iE_k\) in both auxiliary factors without needing to refit or reconstruct any saved \(P_i\). It is not required that \(P'_i\pi=P_i\) on the full carrier. Likewise the saved raw \(P_i^\dagger H D_j\) identities inherit the common \(J^\dagger\) on the left.

For the raw polynomial part, the active row becomes \(\pi_\pm(e_i\otimes K_{C,\pm}(p))\). It descends through the actual old form gauge, checked in all 35 cubic gauge coefficients before projection. The reciprocal is minus raw charge-block extraction after \(j_\pm\) into the old form, with zero metric component. With \(K_{C,-}=K_{C,+}^{\mathsf T}\) and the odd evaluation convention, this verifies all 240 opposite-signed polynomial Ward coefficients, without inverse momentum. This verification is separate from the pure-time chart for \(P'_i\).

The resulting count is \(600|600\), so the parity mismatch is removed in this weaker geometry. No all-momentum extension of \(P'_i\), active-to-dual closure, or other auxiliary brackets have been proved. In particular this does not undo the obstruction to retaining the original raw returns off \(I\).

[Checker](../../../scripts/offshell11/p05_doublet_carrier_image_quotient.py) · [Explicit kernel, quotient, and section](p05_doublet_carrier_image_quotient-20261202.json).
