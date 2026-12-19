# A 36960 row with extra outputs

Work with [MIXED](MIXED.md) and [ORDER2](ORDER2.md). Any homogeneous
weight-two list containing a nonzero 36960 output fails the local
free discarded-image test. This includes joint pencils, not just
the isolated systems of [ALL36960](ALL36960.md). The argument uses
the generic kernel only to obtain necessary conditions at zero.

## Forcing the plane

Use A = row0 - row1, B = row1 (36960), C = row0 + 8 row1,
D = row1 (4224), J = 302016. The 36960 line is xA+(x+y)B.
For x(x+y) nonzero, pure constraints in either direction are
necessary as in ALL36960. That test covered 74 D5 positions (last
sign paired). [Complement](slopes36960/src/bin/ab_complement.rs)
covers the other 92, including the **entire** horizontal residual
after pure elimination even when the rank gap is zero. Integer
reconstruction, charge convention and raw probes are unchanged.

The [guard](ab_guard.rs) joins all 166. Of the old 74 only two with
positive plane-kernel cap occur, 53111 and 62200, both with recorded
full residuals. In a zero-cap position with pure rank equal to the
plane lower bound, the latter is already the whole gauge-subtracted
multiplicity. Else use the actual residual. On each remaining pair
of columns every residual is (6r,-5r), over the integers. The
interleaved even pivots give independent r's. There are 22 such
pivots on 18 positions. Thus:

* The plane ranks are exact. The stacked residual rank is the
  number of these pivots, since both projections have the same
  row span after restriction. At 5:1 the residual is zero and
  the exact pure ranks match special36960.log.
* Off 5:1, the residual of the line is (x-5y)r. Thus its kernel
  equals the plane kernel, not merely its dimension. This
  survives intersection with any additional equations.

[Guard output](ab_guard.log) includes sign controls. By the same
exact plane ranks, the lower bounds on B+C (here meaning both
equations) in [ENDPOINTS](ENDPOINTS.md) show equality there too:
ker(A,B) lies in ker(B,C) since C factors through G and ker A = ker G.
Now add the G detector without changing any such kernel; use the
classification ending in [GD-HOOK](GD-HOOK.md). Equality over the
generic field suffices by torsion-freeness of the targets.

The endpoint x+y=0 is itself a detector. At x=0, B with no Cartan
row is covered by [COVERAGE](COVERAGE.md); B with C was just handled,
and B with a mixed 4224 row is [ENDPOINTS](ENDPOINTS.md). Pure D
with B uses COVERAGE. J or 137280 anywhere has already been
classified (see [JFINITE](JFINITE.md), [CARTAN-THREE](CARTAN-THREE.md)).

## 5:1, denoted L

An added 4224 with D component uses [JOINT-PENCILS](JOINT-PENCILS.md).
L alone and L with C alone are ALL36960 and ENDPOINTS. A second
independent 36960 includes A. For other additions we need a new
test even though L alone has a negative character: a negative
contribution could disappear.

Use [the full-kernel method](CD-LOW.md), here imposing
5 row0 + row1 on all eight 36960 probes. The 35 positive bounds
in [l5_select.txt](l5_select.txt) use the L ranks just checked.
[l5_bank](l5_bank.rs) retains the full raw kernel including gauge
and applies the extra probes in that basis. [Bank receipt](l5_bank.log),
[stream digest](l5-bank.sha256). All seven low singles and both
endpoints of both low pencils have empty or strictly separated
support [check](l5_check.log). For a finite residue, [gcd grouping](l5_groups.rs)
**retains** both 10240 positions with no selected full minor
(44400, 62220) in every group. Away from the listed factors these
two alone have costs -1,-1 by the same endpoint separator.
The 1408 factors each have strict separation. For 10240 only
the residue 26t+75=0 needs more work. Here t is the second over
the first anchor coefficient in U+tV. [Groups](l5_groups.log).

## The 10240 residue: division before reduction

Let p=2147483647. [Guard](l5_guard.rs), [log](l5_guard.log):
156 selected polynomials, 70 gcds. Outside the singlet and
44400,62220, the only possible support is twelve positions.
At each, the gcd of selected reduced k-minors is a unit times
(26t+75)^d with d=1 or 2. The d sum to 15. They agree individually
with the exact kernel dimensions **after gauge** for J and 26:-75
in [J10240](J10240.md). On that kernel L has zero additional
rank by [j26plus](j26plus.log), field B in its extra lines.
So without J the literal kernel has dimension at least d there.

Here is why neither a slope with a pole in a chosen basis nor a
hidden nearby root escapes. The raw string frame lifts over the
local integers at p. L has the same rank there and in the residue
field. A unit pivot block therefore lifts the whole modular
kernel basis (change basis by a unit if necessary). Lift the
constant horizontal row combinations used for the selected minors
as well. The rank at the rational point -75/26 is at most k-d,
so each k-minor is divisible by (26t+75)^d, by multilinearity in
its columns. Division preserves integrality since 26 is a unit.
At least one divided minor is a unit at the residue, by the
computed gcd. Hence the original rank is full at any nonliteral
point reducing there. This is a local statement and needs **no**
assumption about degree at infinity. The same unit shows the
literal rank is at least k-d (any smaller rank would force one
more factor). This argument applies simultaneously after choosing
an algebraic specialization as in MIXED-LOW, keeping t different
from the literal root when required.

Off the literal point only 00000,44400,62220 can remain. Each
is individually forced to zero by [jtiny](jtiny.log). At the
literal point 44400 has cap one; 62220 has cap two before the
low row, but the guard finds a nonzero coordinate 1809453804
in the restricted row, cutting it to at most one. Both have
literal J lower count one. Thus **all fourteen nonsinglet
spaces** agree with their subspaces obtained by adding J.
The singlet costs zero in the adjoint formula. Including Tor,
the bound is again 1+5-2-2-1-2 = -1 by [j26_check](j26_check.log),
including the positive 62220. No monotonicity of that lower
count is assumed. An extra C forces G on the fourteen spaces
by CARTAN-THREE, since J already vanishes there. Their G ranks
equal their dimensions in [j26](j26.log), so only the impossible
singlet remains. Any other independent low equation is handled by
a strict support case above (two 10240 lines include the endpoint).

## Reproduction

Locked release build in slopes36960 with overflow checks. The
complement inputs partition the ordered difference of plane36960.log
and positive36960.txt by line number modulo four. Use ab_complement
on each, then ab_select and ab_guard. The l5 readers mirror CD-LOW,
using g_rank and cd_pencils unchanged with l5.data; l5_guard takes
that same file as argument. Standalone builds use optimized Rust 2021
with overflow checks. This is a statement about the given ordinary
presentation, not strict off-shell irreducibility in general.
