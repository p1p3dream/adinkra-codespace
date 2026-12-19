# A tight twelve-channel tree

Continue [SEVEN-SPARE-LIFT](SEVEN-SPARE-LIFT.md). This removes all six
remaining seven-package lists starting with 83 and leaves **22**.
It is a necessary condition on a free deletion at the momentum origin.

Take the whole height-15 top and mark its T=5311 multiplicity
t=x83>0. The other types and coefficients are

    5111: x82-t, 3311: x79-t, 3111: x78-x82-x79+t, 1111: x77+x79-x78.

By the minuscule rule the channels of S tensor T are all concatenations

    64,62,44,42    with    22,20,00.

For every suffix the capacities at 14 in prefix order are exactly
x83,x82,x79,x78. They equal the full input multiplicities: the feeders
are T alone, T and 5111, T and 3311, and finally all but 1111.
No positivity of an individual spectator is assumed. These are the
actual two layers: descent in a single Spin(11) highest type changes
height by even amounts. The [check](ten_tight5311.rs) scans the
full top and verifies equality columnwise, including 33 and each
of the six possible extra labels. See [the tree](ten_tight5311.log).

Apply [SEVEN-TREE](SEVEN-TREE.md) with all twelve vertices.
The hit premise is just fixed nonisotropic label injectivity on each
side. Start at 6422. Join 6222 and 4422 to it, and 4222 to 6222.
Every step costs zero by [joint loss](SEVEN-CHILD.md): every feeder
at the child has a [loop](PF-LOOP.md) there. For each prefix, descend
from 22 to 20 to 00. On each of these edges all feeders are shared
and every one transfers by [adjacency](ADJACENT-BLOCKS.md).
The original edge costs are therefore also zero. The root inequality
is 2t <= t, impossible. This uses no numerical Casimir test, no
assumption that the kernels split by species, and no ray truncation.
