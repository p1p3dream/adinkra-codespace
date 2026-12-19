# Neither-pure (2,2): a rational residue obstruction and two scale-axis boundaries

Scope: fixed c=0, total and visible rank four, TN-free neither-pure normals, at the split prime 13 with i=5. This exhausts rational normal residues in P³(F13) × P³(F13) with nonzero middle normal parts. It does not exhaust normal residues in extensions of F13 or prove a global characteristic-zero exclusion.

## The joint linear and closed quadratic gates

On response rank three and invertible joined graph T, each of the four unnormalized scales gives graph offsets by the same literal T solve. The H common-shift conditions are linear in those scales. The [pinned transverse row](p05_doublet_carrier_rank4_both_two_nonpure_transverse_quotient-20261202.md) is linear as well: its joined outer response is the ordered pair of graph offsets applied to m. Testing the four outer normals on both middle generators therefore adds eight linear rows to the four H TN rows. This makes a 12×4 matrix before any metric, higher-order fit, or normalization choice.

On its projective kernel impose the closed reciprocal quadric p=sL tL=sR tR, allowing p=0. For each pinned transverse row the paired actual TN targets and TN-kernel equation can also be written homogeneously without dividing by p: subtract p times the physical-middle and deviation baselines from g(u) hat Gamma_i + hat s_i (M(u) k_i) h_i. Both u and hat Gamma_i are linear in the scale vector, so those last conditions are quadratics. At p=0 they are only closure conditions, not a prescription for any physical row.

## Exact enumeration and the unresolved boundary

The checker enumerates all 2,366 normal directions per side and evaluates the two profile determinants by literal exterior pairings. Of 50,514 profile pairs, 226 have a response rank drop and 4,171 further pairs have a joined graph rank drop; these are not decided by this chart. The 46,117 good-pivot pairs split as follows.

| H common-shift state | Number of normal pairs | Result of adding the eight pinned profile equations |
| --- | ---: | --- |
| Scale rank four | 38,594 | No H scale line |
| Scale rank three, q nonzero | 3,582 | Closed reciprocal test fails before the profile equations |
| Scale rank three, nonzero product | 243 | All 243 give combined rank four |
| Scale rank three, zero product | 3,616 | 508 give combined rank four; 3,108 retain a boundary line |
| H scale kernel dimension at least two | 82 | 14 give combined rank four; 68 retain a boundary line |

Every surviving combined kernel is one-dimensional and is exactly an amplitude axis: [1:0:0:0] or [0:0:1:0], with 1,588 normal pairs on each axis. All 3,176 satisfy the remaining homogeneous quadratic comparisons at p=0. They are unresolved boundary points, not lifts. The scan gives no nonzero-scale transverse seed.

In characteristic zero, no regular transverse lift can reduce to any of the 243 nonzero-product H normal residues: the combined rank-four minor at such a reduction is a unit, which excludes a nonzero projective scale even over extensions at those same normal residues. More broadly, any prospective transverse lift with good pivots and a rational normal reduction at this prime must reduce its scale to one of the 3,176 axes. A nonzero product in characteristic zero can reduce to zero, so one cannot exclude those lifts from this finite-fibre result. Bad pivots and non-rational residue fields also remain open.

For a local continuation from the first axis, normalize sL=1 and eliminate tL=sR tR. The allowable nonzero scales then require sR tR≠0. The other axis has the symmetric chart. A further algebraic or local saturation step at these axes is needed before they can be discarded from characteristic-zero lift search.

[Checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue.py) · [Residue and boundary receipt](p05_doublet_carrier_rank4_both_two_nonpure_transverse_residue-20261202.json).
