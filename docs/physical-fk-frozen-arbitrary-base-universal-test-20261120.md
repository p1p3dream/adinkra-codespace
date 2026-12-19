# A universal jet test for the frozen physical reachability defect

20 November 2026. The exact uniform annihilator of the defect in selected physical curvature reachability has the form \((q)+\mathfrak m^d\), with **\(2\le d\le20\)**. The new lower bound is witnessed by 44 independent Einstein directions on a null line of dual numbers. A single coefficient module represents the full arbitrary-base problem, so determining \(d\) does not require enumerating all jet bases.

## A necessary and sufficient polynomial identity

Let \(S=\mathbf Q(i)[p_0,\ldots,p_{10}]\), \(q=p^2\), and \(R=S/(q)\). Keep the actual maps \(F:U\to P\) and \(E:P\to Q\) on central free modules. For an \(S\)-module \(B\), define the reachability defect by
\[
\mathcal D(B)=\ker E_B /(\ker E_B\cap\operatorname{im}F_B).
\]
The [polynomial identity](physical-fk-selected-equation-q-factorization-20261120.md) \(HE=qI_P\) puts every kernel element in the ambient module over \(B[q]\). A uniform multiplier for all \(R\)-modules is therefore a uniform multiplier for all \(S\)-modules, by taking actual lifts over \(B[q]\) and including them in \(B\). The reverse implication follows by testing \(R\)-modules as \(S\)-modules.

Over \(R\) form the single coefficient module \(B_* = \operatorname{coker}(E_R^*:Q_R^*\to P_R^*)\). For a free basis \(v_i\) of \(P_R\) and its dual basis \(v_i^*\), the element \(x_*=\sum_i v_i\otimes[v_i^*]\) is the tautological selected solution on \(B_*\). Indeed a tensor in \(P_R\otimes_R B\) is a map \(P_R^*\to B\); it solves the equations exactly when that map factors through \(B_*\). In particular every selected solution on every \(R\)-module is a base change of \(x_*\) along such a map.

For \(r\in R\), \(r[x_*]=0\) in \(\mathcal D(B_*)\) if and only if there are central polynomial matrices \(L:P_R\to U_R\), \(D:Q_R\to P_R\) with
\[
 r I_{P_R}=F_R L+D E_R .
\]
In one direction lift any source tensor realizing \(r x_*\) through \(U_R\otimes P_R^*\to U_R\otimes B_*\). The difference from \(rI\) lies in the image of \(P_R\otimes Q_R^*\), exactly the second term. The other direction follows by applying the identity to \(x_*\), and then to all solutions by the universal property. No extra condition \(E_RF_RL=0\) on all of \(P_R\) is necessary for this equivalence: it suffices that the source curvature solve the selected equations on their kernel. Equivalently the exact ideal over \(R\) is the annihilator of the identity tensor's class in \(\operatorname{coker}F_R\otimes_R\operatorname{coker}E_R^*\).

The ideal is Lorentz invariant. Over the split characteristic-zero field the homogeneous shell coordinates \(R_j\) are the pairwise inequivalent irreducible tracefree symmetric tensor representations. Therefore an invariant ideal is a sum of complete homogeneous pieces. The [twentieth-power upper bound](physical-fk-frozen-arbitrary-base-direct-bound-20261120.md) makes it nonzero; multiplication by linear momenta propagates the first included piece to all higher degrees. This proves the stated power form, with descent by linear solvability. Testing one fixed nonzero null linear form to the \(j\)-th power suffices at each exponent, because its orbit spans \(R_j\). Thus at most five polynomial membership tests suffice by binary search on the interval below. This is a finite criterion, not a claim that the large membership computations have run.

The [global polynomial unit cancellation](physical-fk-frozen-selected-vertex-compression-20261120.md) reduces the coefficient module in this test to exactly 4,026 generators without localization or loss of constraints in the curvature target.

The [dual equation split and free factorizations](physical-fk-frozen-universal-dual-split-20261120.md) subsequently isolated the 1,144 vertex generators and improved the exponent interval to \([2,4]\). Only the degree-two and degree-three membership tests remain necessary.

## Forty-four first-jet obstructions

Choose a nonzero null covector \(p_*\); restrict momenta to \(p=t p_*\). The [top-volume isomorphism](physical-fk-frozen-null-top-volume-readout-20261119.md) gives a selected polynomial solution for each pure ordinary degree-four Weyl generator. In the homogeneous Einstein packet, the weights of \((G_4,R_\psi,\mathsf R)\) are \((38,39,40)\) with charge weight one and momentum weight two. Since the top Maxwell coefficient is zero and the Spin-centre parity is even, the largest possible coefficient degrees in the three PBW exterior bands are \((30,31,32)\). Thus every component of the restricted solution is divisible by \(t^4\). Divide by that common monomial in the **polynomial line ring** and call the resulting solution \(z(t)\). It still solves the equations since the equation ambient module is free over the line. Its Riemann top coefficient at \(t=0\) is the ordinary Weyl generator value at \(p_*\).

These values span all 44 transverse tracefree metric polarizations. For example, take a second null covector \(n\) with \(p_*\cdot n\ne0\), take transverse tracefree symmetric \(h\), and form the Weyl seed \(\sum h_{ij}(n\wedge e^i)\otimes(n\wedge e^j)\). Its algebraic Bianchi and Ricci traces vanish, and double contraction with \(p_*\) followed by the metric double curl gives a nonzero multiple of the ordinary curvature of \(h\). The [exact replay](../results/fk_eq40_20261031/physical-fk-frozen-arbitrary-base-universal-test-20261120/exact.json) verifies all 44 basis readouts and the trace and Bianchi conditions in literal coordinates.

Now use \(B=k[t]/(t^2)\) with this momentum action. The actual frozen Riemann extraction has two explicit momentum factors, so its entire metric curvature image on \(B\) is zero. But \(t z(t)\) is still a selected solution and has nonzero Riemann top coefficient, of order \(t\). The 44 choices give linearly independent such classes in \(\mathfrak m\mathcal D(B)\), detected by that coefficient. There is no division by a nilpotent in this argument: the division preceded reduction to \(B\). Hence the uniform exponent is at least two. Neither this test nor the upper bound constructs the independent frozen gauge arrow \(K\).
