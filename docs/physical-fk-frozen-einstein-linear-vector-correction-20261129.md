# The only vector-gauge correction to an Einstein linear lift

29 November 2026. Quotienting by the actual vector gauge leaves exactly **one** possible covariant extension-class correction to a linear Einstein lift. It is the ordinary vector-gradient obstruction inserted in the top PBW word of the actual frozen vector gauge. This reduces the Einstein part of the fully quotiented first-power question to a specified comparison of extensions. It does not decide that comparison.

## Ordinary Einstein Ext presentation

Write $R=k[p]/(p^2)$ and $\mathfrak m=(p)$. After trace reversal, the polynomial ordinary Einstein potential module on the shell is
$$
 P_h=\ker\bigl(R\otimes S^2 V\xrightarrow{d}R\otimes V\bigr),
 \qquad d(H)=Hp.
$$
This uses injectivity of the symmetric gradient over the shell domain. Let $D=\operatorname{coker}d$. Contraction by a nonzero covector on symmetric tensors is onto, so $D$ has finite length, supported at the vertex. Over the ten-dimensional Cohen–Macaulay shell, $\operatorname{Ext}^i_R(D,R)=0$ for $i<10$. The two exact sequences for $d$ give
$$
 \operatorname{Ext}^1_R(P_h,R)=0,\qquad
 \operatorname{Hom}_R(R\otimes S^2 V,R)\twoheadrightarrow \operatorname{Hom}_R(P_h,R).
$$

Let $G_h$ be the free ordinary vector gauge module, with the shift that makes $g:G_h\to P_h$ degree zero. The trace-reversed form of $g$ is $p_a\xi_b+p_b\xi_a-\eta_{ab}(p\cdot\xi)$. The ordinary curvature sequence $0\to G_h\to P_h\to\mathcal M_h\to0$ then gives
$$
 \operatorname{Ext}^1_R(\mathcal M_h,R)=\operatorname{coker}g^*.
$$
Up to the shift and invertible trace reversal, this is the quotient of $R\otimes V$ by the symmetric relations $p_i e_j+p_j e_i$. Its degree zero is $V$, its degree one is $\Lambda^2 V$, and every product of degree two is zero: $p_i p_j e_k=-p_i p_k e_j=p_j p_k e_i=-p_i p_j e_k$. Thus its two pieces have dimensions **11 and 55**. The result is a presentation, not just an annihilator bound.

For any finite free module $W$, the same proof identifies $\operatorname{Ext}^1_R(\mathcal M_h,W)$ with $\operatorname{Hom}_R(G_h,W)$ modulo maps extending to $P_h$. A representative $G_h\to W$ is the pushout of the ordinary Einstein potential extension by that map.

## Apply it to the actual vector quotient

Put $U_0=Y/\overline M$ and $U_1=Y/N$ in the [frozen shell notation](physical-fk-frozen-selected-extension-multiplier-ideals-20261129.md). The kernel of $U_0\to U_1$ is the image $G_f$ of the actual frozen $K_v$. As a central module it is free on all ordered PBW words times the ordinary vector parameters. Indeed $hK_v=g$ is injective coefficient by coefficient over the shell and $h$ vanishes on $\overline M$. Restrict to the pure Einstein curvature summand, and write $e_0$ for the resulting $U_0$ extension with curvature kernel $J_0$. Since the $U_1$ extension is its pushout along $J_0\to J_0/G_f$, exactness of the long Ext sequence shows
$$
 a[e_1]=0
 \quad\Longleftrightarrow\quad
 a[e_0]\in \operatorname{im}\bigl(\operatorname{Ext}^1_R(\mathcal M_h,G_f)
                            \longrightarrow\operatorname{Ext}^1_R(\mathcal M_h,J_0)\bigr).
$$
If the covariant family of linear multipliers lies in this image, the correcting family can be chosen covariantly and homogeneously. This follows from complete reducibility on finite-dimensional orbit spans, not an assumption about a putative section.

At source weight $r+2d+\epsilon$, the actual $K_v$ adds two to the weight of a vector parameter in PBW degree $r$ and coefficient degree $d$. For an ordinary vector parameter of degree $s$, the corresponding metric potential has coefficient degree $s+1$. Its top PBW metric weight after multiplication by $a=p(u)$ is $32+2(s+1)+2=36+2s$. Thus a correcting map from $G_h$ to a PBW component of $G_f$, of coefficient degree increase $e$, must obey
$$
 r+2e=34.
$$
The Ext presentation allows only $e=0,1$ on each free PBW component, so **only $r=32,e=1$ survives**. The top exterior spin word is invariant. At that word, the three Lorentz tensors for a linear correction are
$$
 p(u)\xi,\qquad p(u\cdot\xi),\qquad u(p\cdot\xi).
$$
Modulo the transpose of the symmetric gradient, the first two give opposite antisymmetric tensors in $p,\xi$, and the third is zero. Hence the space of covariant linear corrections is one-dimensional. Its coefficient is fixed by the top metric readout: the map of extensions from $U_0$ to the ordinary top metric potential sequence sends $G_f$ to $G_h$ by taking the top vector coefficient. The ordinary class multiplied by $a$ is nonzero in this channel. The only possible preimage in the actual vector quotient test is therefore the pushout along
$$
 \xi\longmapsto K_v\bigl(a\xi\,\operatorname{vol}_{\rm PBW}\bigr).
$$

Equivalently, for the Einstein summand it suffices and is necessary to test whether there is a central-linear lift from $P_h$ into $U_0$ of $a$ times the curvature map, whose value on $g(\xi)$ is precisely this actual vector shift. Prescribing the restriction amounts to equality of the two Ext classes, by the connecting map on $\operatorname{Hom}(G_h,J_0)$. The comparison may not be replaced by testing arbitrary pure-gauge metric values: the source correction is fixed in the actual PBW carrier.

The independently completed linear **matter** packets already have ranks **119** (Einstein, 628 inputs) and **312** (Rarita, 1,864 inputs). Both attain the full characteristic-zero ceiling, lift the normalized target, and keep cross-metric curvature zero. They neither solve the separate metric comparison nor furnish independent matter gauges. The full central quotient annihilator remains either $\mathfrak m$ or $\mathfrak m^2$. The right-PBW annihilator is still zero on the exact shell.

[Ext presentation, weight and invariant checks](../results/fk_eq40_20261031/physical-fk-frozen-selected-extension-multiplier-ideals-20261129/Einstein-linear-vector-correction.json); [independent Einstein linear matter seal](../results/fk_eq40_20261031/physical-fk-frozen-selected-extension-multiplier-ideals-20261129/Einstein-linear-complete/physical-membership-257.json).

## Construct the affine boundary value

Let $\omega$ be the invariant top PBW volume. Write the actual $K_v(\xi\omega)$ as $\sum_{i,k}T_{ik}p_i\xi_k$. This expression is linear in momentum: the frame is the degree-31 contraction of its one-charge term with $\omega$, and the scale is its momentum-linear degree-32 term. For $a=p(u)$ define a regular map into the free source by
$$
 L_g(u,h)=\tfrac12\sum_{i,j,k}u^j T_{ik}
       \bigl(p_i h_{jk}+p_j h_{ik}-p_k h_{ij}\bigr).
$$
On an actual gradient $h=g(\xi)$, the expression in parentheses is $2p_i p_j\xi_k$. Thus $L_g(u,g(\xi))=K_v(a\xi\omega)$ already before the invisible quotient. The proof checks all 726 quadratic gauge monomials, including repeated indices. In particular $F L_g$ annihilates $G_h$ and defines a map $\mathcal M_h\to P_R$. This does not yet assert that its image satisfies the selected Euler and descendant equations.

The top metric of $L_g$ is exactly $a h$: on these two highest source bands the top-$h$ readout has no additional momentum factor, and $hK_v=g$ gives the constant top-$h$ coefficients of all $T_{ik}$. The two crossed terms in the symmetric tensor cancel. Thus the difference between the desired selected lift and this prescribed boundary value has zero top metric curvature. The remaining comparison is lower-PBW compatibility, not choosing another top gauge.

More explicitly, subtract $F L_g$ from $a$ times the inclusion of the pure Einstein sector into the actual selected curvature target. The difference must be in the image of
$$
 \operatorname{Hom}_R(\mathcal M_h,U_R/\overline M)
       \xrightarrow{F_R\circ -}\operatorname{Hom}_R(\mathcal M_h,P_R).
$$
This is equivalent to the Einstein part of the first-power fully quotiented lift: subtracting $L_g$ forces the remaining lift to vanish on $G_h$, hence to factor through $\mathcal M_h$. Conversely a solution of the displayed residual condition, added to $L_g$, has the prescribed actual gauge value and produces the full selected curvature.

There is a finite first comparison in the regular free source, before the invisible quotient. The ordinary dual satisfies $(P_h^*)_\ell=(S^2V\otimes R_\ell)/(V\otimes R_{\ell-1})$ via the transpose of divergence. The 18 independent character controls give 454 frame and six scale covariants. Fixing the actual gauge value imposes 156 frame and three scale conditions and leaves exactly **298 frame plus three scale directions**, band-by-band the metric inventory counted independently. All occurring coefficient degrees are at least one, so gauge restriction is onto by the ordinary Ext presentation. A positive literal residual comparison on these 301 directions suffices. A negative result before the invisible quotient does not exhaust the full comparison. [Affine input and top-metric controls](../results/fk_eq40_20261031/physical-fk-frozen-selected-extension-multiplier-ideals-20261129/Einstein-linear-potential-affine-residual-inventory.json).
