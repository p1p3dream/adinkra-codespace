# Complete two-theta, one-spectator, one-derivative metric family

**Result.** This complete finite constructor family misses the corrected residual. On the two fixed corrected seeds its characteristic-zero image has rank four, and the diagonal map is injective on that image. This does not test the full allowed \(B_8\) domain.

## The three channels and the exact relations

Couple the two added theta factors first. The literal \(C\Gamma_I\) are skew at ranks \(0,3,4\) and symmetric at ranks \(1,2,5\). The skew dimensions \(1+165+330=496\) exhaust \(\Lambda^2 S\). The Clifford words of ranks 0 through 5 have Gram \(32I\) and exhaust \(\operatorname{End}S\). Each exterior type occurs once there, so pairing it with the output derivative direction and the frozen spectator has precisely the three invariant channels.

For one increasing tuple \(I\), let \(K_I=\theta^T C\Gamma_I\theta/2\), and set
\[
 P_k(v)F=\sum_{|I|=k}\eta_I K_I(\Gamma_Iv)^a\partial_{\lambda^a}F,
 \qquad k=0,3,4 .
\]
The derivative direction is contravariant; \(C\) identifies the other spinor in the covariant theta pair. The product \(\eta_I\) lowers the matched vector indices, so there is one minus sign for a time index. Increasing tuples are used once; no extra \(k!\) appears. The half in \(K_I\) converts both antisymmetric entries to a single exterior coefficient. These are global invariant constructors on the two already bound scalar or symmetric-traceless seeds.

The exact 507,904-entry Fierz identity for the earlier vector-gamma constructor is \((11P_0+5P_3+3P_4)/16\), not a fourth channel. The rank-zero orbital tensor \((v^TC\theta)(\theta\cdot\partial_\lambda)\) gives \((-P_0+P_3-P_4)/16\). The latter acts as zero upstairs on either defining \(\Phi_0\): each finite inclusion coefficient is an \(h\)-output, and \(b=\theta\cdot\partial_\lambda\) preserves the Euler degree and has \(b^2=0\). Thus each actual seed contributes at most two image columns in characteristic zero. On these inputs the vector-gamma constructor is \(P_0+P_4/2\).

## Literal image and diagonal cancellation

The six columns are the tops of \(-P_k(v)\Phi_0/4\), in the same \(20\mathcal D\) scale as the preceding two-seed test. All were evaluated on the sealed 42-row chart. The two historical rank-zero columns and the vector-gamma column are reproduced exactly modulo 65521 after their stated normalization changes.

The four-column minor on rows \((0,6,5,3)\) and columns \((0,1,3,4)\) is **58991**, entirely inside the seven diagonal rows. The two upstairs relations give the characteristic-zero upper bound four for both maps. Therefore \(\operatorname{rank}M=\operatorname{rank}JM=4\), and the actual joint diagonal kernel is exactly the two relations \((1,-1,1)\), one per seed. Those relations are killed by \(M\), so \(M(\ker JM)=0\), without imposing separate diagonal vanishing on each column.

The corrected residual has \(Jr=0\) but row 7 is **64470** in the same scale. This row separates it from \(M(\ker JM)\). The augmented minor on rows \((0,6,5,3,7)\) and columns \((0,1,3,4,r)\) is **48846** modulo 65521. It also certifies exclusion from the full image of these six submitted columns, in characteristic zero.

[Receipt](p05_full32_metric_b8_fierz_family-20261203.json), with literal columns, pivots and exact kernel relations. No angular read or \(A_6/Y_5\) constraint was changed.
