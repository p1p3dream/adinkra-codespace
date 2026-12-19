# P05: Shared real-charge spectator-signature screen

All three complement rosters pass this necessary signature screen. The two real pinned charges give the same spectator multiplicity inertias, and the two sets of bounds admit **17,136**, **9,936**, and **2,736** shared signature allocations for \(c=0,1,2\). Every feasible allocation is archived. This does not construct a complement or a solution of the remaining brackets.

## Literal real charges and exact multiplicity inertias

In the pinned eight-charge coordinates, the checker obtains \(q_R=-e_0+e_6\) in the right chiral four-plane and \(q_L=e_0+e_6\) in the left chiral four-plane. It verifies that the full opposite spectator algebra annihilates the respective real vector. The actual charge-times-form-dual compact action descends through the pinned \(260\times352\) quotient. Highest vectors for each spectator are then computed in those actual quotient coordinates, without discarding the four non-Euler directions.

With \(P(q)=\sum_i q_i P_i\), the tested target is \(-P(q)^\dagger G P(q)\), with the invariant \(G\) and the frozen compact-equivariant returns. Inertia is computed on each exact highest-weight multiplicity matrix. Both charge/spectator choices give:

| Spectator irrep dimension | Multiplicity in \(A\) | Positive | Negative | Null |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 58 | 26 | 19 | 13 |
| 2 | 57 | 32 | 12 | 13 |
| 3 | 24 | 9 | 5 | 10 |
| 4 | 4 | 0 | 0 | 4 |

Including irrep dimensions gives inertia \((117,58,85)\) on the 260 coordinates for either real charge. These are target-form counts, not counts of propagating physical states.

## One allocation for both spectator tests

For any full complement realization, the target form above is the pullback of the complement form by \(R(q)\). This map is an intertwiner for the stabilizing spectator. On each multiplicity space, pullback cannot increase either inertia index. This criterion is independent of high-block magnitudes and does not impose that any high block vanish.

Use \(p_{ab}\) and \(n_{ab}=m_{ab}-p_{ab}\) for the positive and negative multiplicity indices of one nondegenerate compact complement. For the right spectator, the capacity bounds use \(\sum_a a p_{ab}\) and \(\sum_a a n_{ab}\). For the left spectator use \(\sum_b b p_{ab}\) and \(\sum_b b n_{ab}\). In this problem, total capacities by spectator dimension are \(48,54,30,8\) for all three rosters. The simultaneous nontrivial inequalities are
\[
\begin{gathered}
26\le p_{11}+3p_{13},\ p_{11}+3p_{31}\le29,\\
32\le 2p_{22}+4p_{24},\ 2p_{22}+4p_{42}\le42,\\
9\le p_{13}+3p_{33},\ p_{31}+3p_{33}\le25 .
\end{gathered}
\]
Each displayed bound applies to both expressions on that line; the dimension-four bounds are automatic. The same seven integer variables occur in every inequality.

The exact marginal positive ranges below are not independent intervals. The allocation file lists the complete **joint** feasible sets. Negative counts follow by subtraction from each roster's multiplicities.

| \(c\) | Feasible | \(p_{11}\) | \(p_{13}\) | \(p_{22}\) | \(p_{24}\) | \(p_{31}\) | \(p_{33}\) | \(p_{42}\) |
| ---: | ---: | --- | --- | --- | --- | --- | --- | --- |
| 0 | 17,136 | 0–21 | 2–9 | 8–19 | 0–4 | 2–9 | 0–7 | 0–4 |
| 1 | 9,936 | 0–12 | 5–9 | 8–19 | 0–4 | 5–9 | 0–6 | 0–4 |
| 2 | 2,736 | 0–3 | 8–9 | 8–19 | 0–4 | 8–9 | 0–5 | 0–4 |

As an independent census check, the \((p_{22},p_{24},p_{42})\) constraints have exactly 72 solutions for each roster. The other four variables give 238, 138, and 38 solutions respectively. The products agree with the full enumeration.

This screen does not use fixed-support retests, a global nonlinear fit, or a tilt. No roster is excluded by these two real charges.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_spectator.py) · [Exact receipt](p05_doublet_carrier_spin4_complement_spectator-20261202.json) · [All joint allocations](p05_doublet_carrier_spin4_complement_spectator_allocations-20261202.json).
