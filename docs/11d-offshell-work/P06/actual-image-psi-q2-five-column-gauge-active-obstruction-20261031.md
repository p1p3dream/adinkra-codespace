# A five-column q2 gauge-active obstruction

Five gauge-active source directions are now evaluated at the reference
nonnull momentum `p=z`: the three undressed theta17 copies, the q1
theta19 symmetric spinor, and the q2 theta21 spinor. The two q2
theta21 `30001` copies are **not** included. This is a bounded
five-column exclusion, not a complete q2 gravitino result.

Each column has an exact sparse row export from the same 2,400,846
PBW operator cells, ordered as `Fhat120`, `M_+`, `M_-`, and `N_old`.
The heavy operator products run on the GPU; the small rational row-rank
calculation reads only nonzero cells. The q1 symmetric and q2 spinor
`Fhat120` vectors are exactly equal on all 360 nonzero cells, not merely
on two selected pivots.

The branch conditions must be checked separately. The `C_+` condition
uses `Fhat120`, `M_+`, and `N_old`; the `C_-` condition uses `Fhat120`,
`M_-`, and `N_old`. For either branch, their ranks by successive
channel are `2,3,5`. An exact 5 by 5 witness uses `Fhat120` cells
61,987 and 820,503, the corresponding `M_sigma` cell 782,990, and
`N_old` cells 8,511 and 10,293. Its determinants are

```
C_+: -6131170772166290914047688704000000
C_-: -8997692172140141211524530176000000
```

Both are nonzero. Thus no nonzero combination of these five source
directions simultaneously satisfies the gauge Ward and the selected
constrained-source branch. A five-row certificate suffices for this
negative result; the sparse export also covers all operator cells.
The exact rank receipt is
`psi-gauge-active-q2-stream-v1/five-column-rank.json`, SHA-256
`30f3d868eb5c618fec773ddea5eda1de145f0fce6a736bf127766609f4e43698`.
An independent parser reproduces both branch determinants in
`five-column-independent-branch-audit.json`, SHA-256
`59b4a1fd58c6a47a87704c4541cad3037cfc06b6ae73f664db7277537aede5a5`.

The q2 `30001` gauge-active copies could enlarge the Ward kernel and
change the constrained-source intersection. They must be evaluated
before claiming a complete q<=2 obstruction. The result also does not
address the q2 gauge-inert channels, null physical states, a
supersymmetry chain map, or off-shell closure.
