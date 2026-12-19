# P05: Joint spectator and signed \((3,3)\) signature screen

All three rosters remain feasible under the combined necessary screen. The accepted signed-transfer inequalities leave 17,136, 9,864, and 1,944 shared complement signature allocations for \(c=0,1,2\), respectively. The signs of the actual pulled-back \((3,3)\) block are constrained more tightly than the complement signature alone. No Choi, spectator, or transfer calculation was replayed.

## Combine the tests on the same allocation

Write \(p_{ab},n_{ab}\) for the archived nondegenerate complement allocation satisfying both real-charge spectator tests. Write \(p_H,n_H\) for the indices of the pulled-back \((3,3)\) block, which obey
\[
 0\le p_H\le p_{33},\qquad 0\le n_H\le n_{33},
 \qquad 1\le p_H+n_H\le 7-c .
\]
The lower rank bound incorporates the separate exclusion of \(H_{33}=0\). The accepted signed-transfer identities impose
\[
 p_{11}\ge6-9n_H,\qquad n_{11}\ge10-9p_H,\qquad
 p_t\ge9-3p_H,\qquad n_t\ge5-3n_H
\]
for both \(t=(1,3),(3,1)\). They can be inverted to independent lower bounds on \(p_H,n_H\) for each fixed complement allocation. The checker verifies that equivalence by exact integer enumeration in the actual \((3,3)\) multiplicity rectangle.

## Exact results

| Roster | Spectator only | Joint feasible allocations | Joint allocation/inertia pairs | Minimum rank of \(H_{33}\) | Necessary signs |
| --- | ---: | ---: | ---: | ---: | --- |
| \(c=0\) | 17,136 | 17,136 | 143,136 | 2 | Neither sign individually forced |
| \(c=1\) | 9,936 | 9,864 | 81,144 | 1 | Neither sign individually forced |
| \(c=2\) | 2,736 | 1,944 | 9,360 | 2 | At least one positive and one negative |

For \(c=1\), 72 allocations are removed. For \(c=2\), 792 are removed, and the positive complement multiplicity \(p_{33}\) narrows from \(0\ldots5\) to \(1\ldots4\). Every allocation which survives this screen also permits a full-rank *signature choice* for \(H_{33}\) at its cap, since the inequalities are monotone in both indices. This is not an existence statement for a matrix with that signature.

The allocation artifact specifies every surviving complement allocation and its minimum \(p_H,n_H\). The maximum values are the corresponding \(p_{33},n_{33}\); the pair \((0,0)\) is omitted. The receipt includes the complete inertial pair histogram. These are numerical signature constraints only, not a factorization respecting the common return maps.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_spin4_complement_signed_joint.py) · [Exact receipt](p05_doublet_carrier_spin4_complement_signed_joint-20261202.json) · [Complete filtered allocations](p05_doublet_carrier_spin4_complement_signed_joint_allocations-20261202.json).
