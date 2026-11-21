# Upper primitive1408 pairings also vanish on the fixed state

Starting from the sealed normalized P13, literal L lifts give:

| Degree | Nonzero coefficients | Maximum absolute coefficient |
|---|---:|---:|
| 13 | 145065 | 9900 |
| 15 | 244040 | 9900 |
| 17 | 244040 | 19800 |
| 19 | 145065 | 59400 |

There are no intermediate rescalings. All three full Lambda recurrence
checks pass, with 665756 independent contraction checks and 665756 wedge
checks. All five highest equations at all four levels pass, covering 2462260
coordinates. The odd-degree invariant Weyl pairing sign passes on413594
masks. Every error counter is zero.

On the SAME actual constrained-source state

    Y=Q'_11 Q'_13 Q'_14 Q'_16 Q'_31 Q'_1 Q'_30 h0,

at physical e10, the two independently assembled invariant pairings are

    B_17(W_17 L^2 P13, Y_17) = 0,
    B_19(W_19 L^3 P13, Y_19) = 0.

Degree17 has139077 nonzero full-Q path contributions; deleting coordinate4
changes its dot to -230400. Degree19 has66476 nonzero contributions; deleting
coordinate1 changes its dot to614400i. Fresh source-oriented sums reproduce
both changes. Gaussian coefficients are retained, rather than discarded by
assuming every odd-degree pairing is real. Each source check covers293816
nonzero h0 coefficients. The invariant pairing is minus the recorded dot.

Four-mode exact replay passes with zero sanitizer errors:

| Mode | Wall seconds |
|---|---:|
| memcheck | 0.658013 |
| synccheck | 0.452602 |
| normal | 0.207657 |
| replay | 0.230664 |

All payload hashes agree:
`5d105263a460308836e904c6b09aaa7c2f227c4ca6aa5e6726d8234e4107f13b`.
The GPU performs all scientific arithmetic under the shared queue lock.

## Combined interpretation and boundary

Together with the old P3 filtration obstruction and the complete two-copy
1408 inventory, these upper pairings separate the surviving560 extraction
from the BARE theta17/theta19 1408 extraction family on this state. Y has
only doubled little-group weight(3,3,1,1,1), the one highest line of the
relevant560 in each1408 copy. The other little-group summands cannot supply
that weight. Thus testing this line suffices to test the bare1408 output
on Y. Any momentum or gamma-linear combination of already zero bare outputs
is also zero. The earlier normalized r560(Y) remains -400/539.

This does NOT exclude every extraction of the same engineering dimension.
A derivative-dressed lower-theta coefficient in a HIGHER Spin(11) source
representation can transform as a target1408 after momentum contraction.
Such weighted extraction maps are not exhausted by bare17/19 rows. Nor do
these zeros prove that either1408 copy vanishes on all other constrained
states. No physical1408 normalization, equality of maps, target closure,
gauge quotient or irreducibility follows.
