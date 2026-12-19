# No covariant choice of ordinary physical potentials at nonzero null momentum

19 November 2026. This concerns the independent ordinary Einstein, three-form and Rarita-Schwinger Euler complexes at a fixed nonzero null momentum. Their physical quotients exist and have dimensions 44, 84 and 128. The result explains why a covariant choice of gauge representatives cannot substitute for those quotients, even locally at one null momentum.

## The translation action is nontrivial before taking the gauge quotient

Choose lightlike covectors $p,n$ with $p\cdot n=1$ and a transverse orthonormal basis $e_i$ for $1\leq i\leq9$. The nine infinitesimal null rotations act on covectors by
$$
N_i p=0,\qquad N_i n=-e_i,\qquad N_i e_j=\delta_{ij}p.
$$
Their spin action is $\rho_i=\Gamma(p)\Gamma(e_i)/2$. It kills $S_+=\ker\Gamma(p)$, the 16-dimensional null spinor. The operators $N_i$ commute. Denote the Euler kernel by $E$, the ordinary gauge image by $I$, and the physical quotient by $P=E/I$. In each sector, the transverse physical representations together with the literal gauge columns form a complete basis of $E$. Null translations act trivially in $P$.

- **Einstein.** A transverse traceless tensor $h$ transforms by $p\odot h(e_i,-)$. A gauge adjustment $p\odot\xi$ changes its transverse null-translation response by $-\xi_n p\odot e_i$. An invariant representative would therefore require $h_{ij}=\xi_n\delta_{ij}$. Tracelessness gives $\xi_n=0$, hence the physical tensor is zero.
- **Three-form.** The response of a transverse three-form $A$ is $p\wedge\iota_i A$. Write a possible gauge adjustment using its transverse part and its $p\wedge n\wedge v$ part. Only the latter changes this response, by $-p\wedge e_i\wedge v$. Invariance would imply $\iota_i A=e_i\wedge v$ for every $i$. Contracting with $e_i$ again forces $v=0$, and hence $A=0$.
- **Rarita-Schwinger.** Use a gamma-traceless transverse representative $\psi=\sum_i e_i s_i$ with $s_i\in S_+$. Its response is $p s_i$. A spinor gauge shift $p\epsilon$ changes this to $p(s_i+\rho_i\epsilon)$. If it vanishes for every $i$, gamma trace gives $(9/2)\Gamma(p)\epsilon=0$. Then all $\rho_i\epsilon$ and $s_i$ vanish.

Thus every translation-invariant Euler potential is pure gauge. No nonzero physical class, even individually, has a little-translation-invariant potential representative. In particular the exact sequence $0\to I\to E\to P\to0$ does not split under the null stabilizer. This is stronger than a global polynomial no-splitting statement based on the origin.

## Exact ranks and the smallest quotient that permits a covariant section

The [literal component replay](../results/fk_eq40_20261031/physical-component-curvature-quotient-20261119/ordinary-null-little-translation-extensions.json) verifies the actual Euler and gauge matrices, 3,168 Clifford covariance identities, all generator commutators, and exact translation ranks:

| Sector | Euler kernel | Gauge image | Physical quotient | Invariant Euler potentials | Dimensions of successive translation images |
|---|---:|---:|---:|---:|---|
| Einstein | 55 | 11 | 44 | 1 | 10, 1, 0 |
| Three-form | 129 | 45 | 84 | 36 | 36, 0 |
| Rarita-Schwinger | 160 | 32 | 128 | 16 | 16, 0 |

The subspaces spanned by all first translation images are
$$
\mathfrak nE_{h}=p\odot(\langle p\rangle\oplus V),\qquad
\mathfrak nE_{A}=p\wedge\Lambda^2 V,\qquad
\mathfrak nE_{\psi}=p\otimes S_+,
$$
where $V$ is the nine-dimensional transverse space. The graviton's second translation image is the $p\odot p$ line.

There is no common Spin(9) type between $P$ and $I$ in any of the three sectors. Therefore, after quotienting by a stabilizer-invariant gauge subspace $J\subset I$, a Spin(9)-equivariant section must still choose the transverse physical copy modulo $J$. It is a section for the full stabilizer if and only if $J$ contains the translation-closed span of the shifts of that physical copy. The exact span in each sector is $\mathfrak nE$. The smallest gauge quotients that permit such a section therefore remove 10, 36 and 16 gauge directions, respectively. Quotienting by all of $I$ still gives the standard ordinary physical fields.

The conclusion is about covariant comparison at nonzero null momentum. It does not prohibit a frame-dependent gauge choice, give an off-shell formulation, or change the computed curvature of any frozen-family survivor.
