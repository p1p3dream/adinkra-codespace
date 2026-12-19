# Regular four-form relation module

Let $R=\mathbb Q[p_0,\ldots,p_{10}]$, let $V$ be the eleven-dimensional vector
module, and put $\Omega^k=R\otimes\Lambda^kV$. Contraction by momentum defines
the Koszul differential $\iota_p:\Omega^{k+1}\to\Omega^k$.

The coordinate functions $p_0,\ldots,p_{10}$ form a regular sequence in $R$.
The Koszul complex is therefore exact in positive exterior degree:

$$
\ker(\iota_p:\Omega^4\to\Omega^3)
=\operatorname{im}(\iota_p:\Omega^5\to\Omega^4).
$$

This needs no generic-momentum or null specialization. Adding coordinates one
at a time gives the mapping cone of multiplication by the next $p_i$. Each
$p_i$ is a non-zero-divisor after quotienting by its predecessors, so the cone
has no positive homology.

For the old curvature operator $P_G=p\wedge\iota_p$, the Cartan identity gives
$\iota_pP_G=p^2\iota_p$. Since $R$ is a domain and $p^2\ne0$,

$$
\ker P_G=\ker\iota_p
=\operatorname{im}(\iota_p:\Omega^5\to\Omega^4).
$$

Consequently, an $R$-linear polynomial source map $T:\Omega^4\to M$ factors
through the regular image $G_4=\operatorname{im}P_G$ if and only if
$T\iota_p=0$ on $\Omega^5$. The 462 constant exterior-five basis vectors
generate these relations after contraction. This test is polynomial, not an
evaluation of the larger pointwise null kernel. A homogeneous $q$-momentum map
$T$ has relation composite $T\iota_p$ of degree $q+1$; $P_G$ has degree two.

## Dual exact presentation

Let $M=R\otimes\Lambda^*S$, or any free graded $R$-module of target
coefficients. Set $E_k=\operatorname{Hom}_R(\Omega^k,M)$ and
$\delta_k(T)=T\circ\iota_p$. The dual Koszul complex is self-dual with degree
reversed. Its cohomology vanishes below degree eleven and equals
$M/(p_0,\ldots,p_{10})M$ in degree eleven. Hence

$$
\ker\delta_4=\operatorname{im}\delta_3,
\qquad
\ker\delta_3=\operatorname{im}\delta_2.
$$

Every regular-descending four-form source map is therefore
$T=U\circ\iota_p$ for a three-form source map $U$, unique modulo
$U\mapsto U+V\circ\iota_p$ from a two-form source map $V$. At homogeneous
momentum degree $q$, $U$ has degree $q-1$ and $V$ has degree $q-2$. There is no
nonzero degree-zero descending map.

The statement remains true for Spin(11)-equivariant polynomial maps: each
fixed polynomial-degree piece is finite-dimensional, and invariants under a
reductive characteristic-zero group are exact. Thus the regular-curvature
source-map module is $E_3/\delta_2E_2$, shifted by one momentum degree.

This does not decide the weaker image-only relation
$\widehat F T\iota_p=0$, membership in $C_\sigma$, or selector regularity.
