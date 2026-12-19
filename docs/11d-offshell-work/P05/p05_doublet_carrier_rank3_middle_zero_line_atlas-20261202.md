# P05: Mixed rank-three mismatch pairs close; zero-middle \((1,1)\) reduces to eight line pairs

**The rank-three \((0,1)\) and \((1,0)\) branches are excluded for all core ranks and metric signatures** at fixed \(c=0\). The same probe test restricts \((1,1)\) with zero common middle readout to eight finite ordered graph-line pairs. It does not settle those eight cases or the nonzero-middle \((1,1)\) chart.

## One channel detects mixed mismatch

On an original rank-one side with zero common middle readout, all three middle-channel rows of the augmented mismatch have zero original-graph coordinates. The augmented row space has dimension two and projects onto the old graph line, so those middle-channel rows span at most one dimension. In particular their raw readout on the four outer probes has rank at most one. There is no invisible term there. The literal response \(U^\dagger K_1^\dagger S_0^{-1}B_o\) depends only on physical \(A,D\) slots.

For a mixed mismatch pair, the opposite zero graph makes the middle readout zero. The rank-one side has two nonzero physical outer slots with independent source covectors, by the two-plane obstruction on \(TN\). Hence its middle-to-outer probe block is a product of an injective \(3\times2\) matrix of source covectors and a \(2\times4\) matrix with rows \(gT_A,gT_D\), where \(g\) is the common projective graph line. The exact \(2\times4\) matrix has rank two for every complex \(g\). At \(g=(1,u)\) the selected quadratic minors have an explicit Bézout combination equal to one; at \(g=(0,1)\) its rank is directly two. This contradicts the one-dimensional augmented row budget on either orientation, without using a metric fit or selecting a restricted-core rank.

## Both original mismatches one, common middle zero

The joint matrix of the two middle-to-outer probe maps on the eight physical outer coordinates is invertible. Each side reads at most rank one, while the common \(TN\) intersection bound requires the physical outer projection to have rank at least two. It therefore has rank exactly two and meets each probe-map kernel in a line.

The original graph lines \(g_L,g_R\) define the four-dimensional allowed outer-coordinate space. Restrict each middle-to-outer probe map to that space. Each restricted \(4\times4\) matrix must be singular. Their determinants are bihomogeneous of bidegree \((2,2)\) in the two original lines. The exact common-zero calculation gives:

* no solution on either divisor at infinity, including their intersection;
* on \(g_L=(1,u),g_R=(1,v)\), a triangular basis \(P_8(u)=0,\ v=R(u)\), with \(P_8\) square-free of degree eight;
* four of those pairs have aligned transported middle lines and four have independent lines, all in the **zero-middle** portion of the chart;
* each restricted matrix has rank exactly three at each point. The two kernel lines are independent and determine the required outer projection plane uniquely.

The remaining visible-plane lifts over these finite pairs must still pass the same metric, the full augmented core condition, and the remaining cross and Schur tests. The nonzero aligned middle chart is not restricted by the eight-point claim.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_middle_zero_line_atlas.py) · [Receipt, minors, and finite algebra](p05_doublet_carrier_rank3_middle_zero_line_atlas-20261202.json).
