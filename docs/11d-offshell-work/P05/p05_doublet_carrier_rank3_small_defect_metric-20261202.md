# P05: Exact inverse-metric readout below graph saturation

A remaining branch with mismatch \(s=1\) and compressed core rank zero or one does **not** require a separate fit of the three-square inverse metric. For a fixed visible factor, each allowed core inertia determines at most one candidate metric. At \(s=0\) the same holds for compressed core rank through two. This does not assume a zero core unless that is the chosen branch.

Let \(X=J^{-1}\), \(G=V^\dagger S_0^{-1}V\), and let \((a,b)\) be the positive and negative indices of the core on \(\ker L\). For a probe \(v\in\mathbb C^3\) use \(E_v=\operatorname{diag}(v,v,v)\) and an exact basis \(N_v\) for \(\ker(LE_v)\), of dimension \(k\ge3-s\). The core restriction to this probe is
\[
 (v^\dagger Xv) W_v-H_v,\quad
 W_v=N_v^\dagger\operatorname{diag}(1/4,1/2,1/4)N_v>0,\quad
 H_v=N_v^\dagger E_v^\dagger G E_v N_v.
\]
Write the generalized roots of \((H_v,W_v)\) in nondecreasing order \(\lambda_1,\dots,\lambda_k\), including multiplicity. A restriction of the core has at most \(a\) positive and \(b\) negative directions. Consequently
\[
 \lambda_{k-b}\ \le\ v^\dagger Xv\ \le\ \lambda_{a+1},
\]
omitting a bound if its index is out of range. If \(k>a+b\), the indices are in range and in reverse order or equal, so the interval is either infeasible or a singleton. In a nonempty branch the nine usual polarization probes determine \(X\). In particular \(s=1\) with a positive rank-one core uses the **largest** generalized root for each probe; a negative rank-one core uses the **smallest**. The checker computes exact real algebraic roots of the Gaussian-rational Hermitian pencil, retains interval branches, and does not promote probe consistency to a core or cross pass.

At \((0,0)\) the earlier outer rank floor means total core rank two also forces its middle block to vanish. On that chart the faster explicit metric readout is \(X=2P^\dagger G_{11}P\) for \(U=TN P\). The literal outer blocks on the two sides are related by channel swap and the middle block agrees, so a metric readout from one side applies to the other. This verifies only the metric constraint, not that the outer rank is two or that the extra columns extend.

The \(s=1,\ a+b=2\) stratum is **not** determined by these probes in general; a two-dimensional probe may leave a nontrivial interval. Every proposed metric still needs the full compressed inertia, the partner cap, and the appropriate cross and Schur checks.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank3_small_defect_metric.py) · [Receipt](p05_doublet_carrier_rank3_small_defect_metric-20261202.json).
