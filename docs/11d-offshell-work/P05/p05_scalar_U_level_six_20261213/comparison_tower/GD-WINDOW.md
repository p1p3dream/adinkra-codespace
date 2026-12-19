# Why the scalar test cannot finish G,D

In the notation of [GD-SCALAR](GD-SCALAR.md), there are provably
directions in L outside Phi(H). Indeed the rational tests of
[MIXED-LOW section 4](MIXED-LOW.md) imposed **one extra 1408 row**
at 1:63. Dropping that row can only enlarge the kernel. Neither
of its two witnessed D5 types is the scalar intersection type.

| doubled D5 weight | dimension | multiplicity lower bound | including last signs |
|---|---:|---:|---:|
| (10,2,2,0,0) | 42120 | 2 | 84240 |
| (11,3,1,1,1) | 129360 | 1 | 258720 |

Over the generic field the opposite last sign has the same multiplicity
by the momentum reversal and theta rescaling of PLANE36960. Thus
the kernel **outside** the scalar intersection, counted as a quotient
per charge simple, has dimension between 342960 and 12911934.
For the upper bound, sum the 79 type caps on G,D with the same
last-sign convention and subtract exactly 660. The
[receipt reader](gd_window.rs) uses the archived rational and
modular tables in different directions [log](gd_window.log).
It does not repeat their elimination.

These are not physical-state counts. A free-image exclusion cannot
follow by declaring the G,D kernel contained in the scalar module.
Nor does the negative coefficient in the extra-row test automatically
survive removing that row. A further test has to control the other
directions, for example their integral lifts through zero momentum.
