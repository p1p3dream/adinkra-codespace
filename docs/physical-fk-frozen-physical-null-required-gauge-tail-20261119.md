# The physical null Rarita field requires a lower three-form gauge tail

19 November 2026. Scope: the frozen strict relation between the three-form potential and the projected gravitino, at the nonzero null reference momentum. This concerns the already normalized physical null solution and does not add a source or change the 77-column family.

## Why a transverse top-degree representative is insufficient

Let $p=e^0+e^1$, choose $n=(-e^0+e^1)/2$, and let $P=\slashed p$ and $N=\slashed n$. Denote transverse Clifford wedge and trace by $W_9,T_9$. Start with the known normalized physical curvature solution on a minimal active Clifford column. Its physical $A^\top,\psi_{\rm phys}$ can be chosen transverse, with $P\psi_{\rm phys}=0$ and $T_9\psi_{\rm phys}=0$. Both curvatures are in the top radical degree.

Keep only the transverse top-degree three-form representative $A^\top$. In the physical descendant equation
$$
\nabla(p\wedge A^\top)=-\tfrac14 W^2(p\wedge\psi_{\rm phys}),
$$
the terms of $W^2\psi_{\rm phys}$ outside $W_9^2\psi_{\rm phys}$ already have a factor $p$ and are killed by the outer wedge. This follows by expanding $W=W_9+p\wedge N+n\wedge P$ and using $P\psi_{\rm phys}=0$. The remaining equation is the literal transverse identity $\nabla A^\top=-W_9^2\psi_{\rm phys}/4$ in the top radical degree.

The strict gravitino is obtained by taking two full Clifford traces of $\nabla A_3$ and then inverting $T^2W^2$ on the one-form. On the transverse gamma-traceless one-form, the nine-dimensional numerator has eigenvalue $T_9^2W_9^2=7\cdot12=84$. The corresponding full eleven-dimensional normalization is $T^2W^2=9\cdot16=144$. Consequently the representative $A^\top$ delivers only
$$
R_\psi(A^\top)=\tfrac{7}{12}R_{\psi,{\rm phys}}.
$$

A pure-gauge change of $A^\top$ confined to top radical degree has the form $p\wedge(C_{16}+n\wedge b_{16})$. The first term is invisible to both curls by the [literal null reduction](physical-fk-frozen-null-flat-matter-kernel-20261119.md). The second cannot supply the invariant normalized physical response. Indeed the compact little group $\operatorname{Spin}(9)$ fixes that response, so any putative top-only lift could be averaged over it. The averaged $b_{16}$ would require an invariant in the spatial vector tensored with the active minimal Clifford module. The exact Clifford Casimir is 18 on that active module and 8 on the spatial vector 9, so it contains no vector copy. The top radical volume is invariant and does not change this conclusion. Thus **no top-only potential** can give the normalized pair of physical curvatures. A term at degree 14 or lower cannot reach degree 16 through the one-derivative gravitino projection. A degree-15 three-form term is necessary.

## A literal closed tail supplies the missing part

Take the degree-15 three-form to be $p\wedge C_{15}$ with $C_{15}$ transverse. Its four-form curvature is zero. Define its coefficient by the chart equation
$$
P\nabla C_{15}=-\tfrac{15}{14}W_9\psi_{\rm phys}
$$
on the top radical word. This is solvable coefficientwise: the 16 degree-15 exterior complements identify one-to-one with the 16 radical derivative labels, and $P$ identifies those with active spinor labels. The gamma-traceless condition gives $T_9W_9\psi_{\rm phys}=7\psi_{\rm phys}$. Hence $P T_9\nabla C_{15}=(15/2)\psi_{\rm phys}$, and the literal null Rarita formula sends that gamma-traceless value to $(5/12)\psi_{\rm phys}$. The tail has zero Rarita **curvature at degree 15**. Its derivative supplies the missing **degree-16** curvature. Adding it to $A^\top$ gives exactly the original normalized physical pair.

The replay constructs 12,800 nonzero integer-scaled tail coefficients. It verifies zero lower four-form and Rarita quotient entries over 491,520 and 1,310,720 cells, separately checks the $7/12$ and $5/12$ contributions, and compares all 81,920 combined top Rarita quotient cells. This tail is a potential-level construction, not a new claim about which potential representatives come from the frozen source.

A separate replay of the actual known frozen-source witness uses all 1,320,080 collected strict $A_3$ terms. Both literal null-axis $b$ sectors are zero, and the metric and lower matter curvature classes remain zero. Its actual degree-16 and degree-15 potential outputs supply **exactly the same $7/12$ and $5/12$ fractions**. In particular the necessary tail identified here is genuinely present in that earlier source witness. The representative constructed above need not agree with it as a potential, but their differences at matched normalization are invisible to the two curls.

This is a specific failure of taking the ordinary three-form quotient before the strict gravitino projection. The lost lower term is not a separate propagating field; it is a potential gauge representative whose derivative changes the physical gravitino curvature. The result does not give the missing independent target gauge arrows, nor does it turn the 77-column Euler-trivial line into this physical witness.

## Replay

    root=results/fk_eq40_20261031
    data="$root/physical-dual-typed-first-local-gauge-20261119"
    python3 scripts/fk/check_frozen_physical_null_gauge_tail.py \
      "$root" /tmp/frozen-physical-null-mandatory-gauge-tail.json \
      --frozen-source-trial "$data/frozen-physical-matter-one-radical-deficit-typed-20261119.json"

The [receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-physical-null-mandatory-gauge-tail.json) includes both the target-level reconstruction and the actual strict emitter replay.
