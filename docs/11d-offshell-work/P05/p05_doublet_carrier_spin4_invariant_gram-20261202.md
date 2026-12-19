# P05: Exact compact-invariant pairing on the generated even sector

The saved common Gram on the 278-dimensional \(D\)-generated space \(W\) failed compact invariance. Replacing only that pairing by its exact \(\operatorname{Spin}(4)\) average gives a **nondegenerate** Hermitian form. All eight diagonal and 28 polarized old-fermion Gram identities survive. The form has rank **278** and inertia **\((119,159,0)\)**.

## Covariance and construction

On the pinned pure-time section, let \(V_i\colon F_{\rm old}\to W\) be the eight actual quotient evaluations. For each compact generator, write \(j_Q,j_F,j_W\) for its actions on the charge space, the old odd quotient, and \(W\). The checker starts with the literal spin and vector-spinor actions and verifies descent through the tuple relations. In particular,
\[
 j_W V_i= V_i j_F+\sum_k (j_Q)_{ki} V_k .
\]
The eight-charge basis is real and the compact \(j_Q\) is real skew. Set \(S_{ij}(G)=V_i^\dagger G V_j+V_j^\dagger G V_i\). The archived targets in this convention have their diagonal entries doubled. For each of the six rotations and each of the 36 target blocks \(S_{ij}^{\rm old}\), the checker verifies
\[
 j_F^\dagger S_{ij}^{\rm old}+S_{ij}^{\rm old}j_F
   +\sum_k (j_Q)_{ki} S_{kj}^{\rm old}
   +\sum_k (j_Q)_{kj} S_{ik}^{\rm old}=0.
\]
These 216 identities verify that the compact pullback acts on the affine space of solutions, not only on the underlying vector space of forms. Connectedness of the compact group then makes its average preserve the targets.

The checker averages exactly over \(\mathbb Q(i)\), without sampled group elements or another unrestricted fit. For each isotype it constructs an exact highest-weight multiplicity basis and applies the two commuting lowering operators. In the resulting weight basis, let \(h_\mu\) be the invariant squared norm of weight vector \(\mu\) relative to the highest-weight vector. The compact average removes cross-isotype terms and replaces that isotype by the invariant irrep metric tensored with the multiplicity form
\[
 M=\frac{1}{\dim V_\lambda}\sum_\mu \frac{G_{\mu\mu}}{h_\mu}.
\]
Here \(G_{\mu\mu}\) is the full multiplicity block at weight \(\mu\). The checker returns to the pinned tuple basis and reevaluates all six \(j_W^\dagger G+Gj_W=0\) identities and all 36 original Gram identities.

## Exact inertia

Labels are the two \(\operatorname{SU}(2)\) dimensions. The inertia columns are positive, negative, zero.

| Isotype | Copies | Multiplicity-form inertia | Full isotype rank | Full isotype inertia |
| --- | ---: | ---: | ---: | ---: |
| \((1,1)\) | 40 | \((22,18,0)\) | 40 | \((22,18,0)\) |
| \((1,3)\) | 14 | \((6,8,0)\) | 42 | \((18,24,0)\) |
| \((2,2)\) | 34 | \((13,21,0)\) | 136 | \((52,84,0)\) |
| \((3,1)\) | 14 | \((6,8,0)\) | 42 | \((18,24,0)\) |
| \((3,3)\) | 2 | \((1,1,0)\) | 18 | \((9,9,0)\) |
| **Total** | | | **278** | **\((119,159,0)\)** |

This eliminates a forced radical and the compact-invariance obstruction on the pairing restricted to \(W\). It does **not** make the saved individual \(P_i\) into a covariant family. In particular, no \(P^\dagger G D\) or \(P^\dagger G P\) identities for the new pairing, complement action, active-square fit, or finite tilt are asserted.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_invariant_gram.py) · [Exact receipt](p05_doublet_carrier_spin4_invariant_gram-20261202.json) · [Pinned matrix](p05_doublet_carrier_spin4_invariant_gram_matrix-20261202.json).
