# A connected first-jet obstruction at arbitrary multiplicity

Work in the [strict free deletion category](FREE-DELETION.md). Fix
a top Spin(9) type T with multiplicity t. Use [SIX-GRID](SIX-GRID.md):
vertices are the distinct channels in S tensor T, edges the nonzero
gamma blocks. Choose a tree R rooted at a vertex o with a nonzero
loop. Assume no pure T line on either side can miss every first
channel of R. All other top types and all maps between copies are
allowed. Write u_i for the full available multiplicity at vertex i
one height below the top. Then

    2t <= u_o + sum_{ij in tree} (u_i + u_j - 2 r_ij).

Here r_ij is any certified lower bound on the sum of multiplicities
of **all** top types transferring across ij, not just T. The edge
price is nonnegative. There is no corresponding spectator subtraction
from u_o; see the [rank-two example](seven-local/TREE.md).

## Proof

Write P_i for first input multiplicities of dimension p_i, and
K_i in P_i, D_i in P_i* for the two full kernels. By the
[transverse derivative](TOP-FOUR.md),

    dim K_i + dim D_i >= 2p_i-u_i,
    C_ji K_j annihilates D_i,   C_ij K_i annihilates D_j.

C_ji goes from j to i. The gamma transfer is block diagonal across
top types, scalar times identity on their multiplicities by minuscule
branching. For either orientation a linear combination of matrix
entries may be chosen nonzero on all contributing types at once:
avoid finitely many proper hyperplanes. The compact adjoint gives
the same list in reverse. This supplies rank at least r_ij.

Intersect first kernels **on the marked t copies** along the rooted
tree, parent before child. At the root the two intersection dimensions
sum to at least 2t-u_o by restriction. At edge i to j, every still
surviving forward vector x annihilates the T projection of D_i:
use the nonzero T transfer from the parent of i or the root loop.
Thus x inserted in P_j belongs to Ann(C_ji^* D_i), which contains
K_j. The loss at this step is at most

    p_j - r_ij + p_i - dim D_i - dim K_j.

The dual argument uses Ann(C_ij K_i) and exchanges K,D. The two
losses sum to at most u_i+u_j-2r_ij. At completion both intersections
are zero by the hit premise. This proves the inequality, without
asserting a decomposition of kernels. If t=0 each edge price is
already nonnegative by the two orthogonalities and capacity alone.

## Certifying the hit premise

On a missing line use the whole-top differentiated square before
projection back to that line. The invariant endomorphism in SIX-GRID
must have identity symmetric part and be supported on the complement
of R. The cubic (B-9)(B-5)(B+3) kills it. Full column rank of those
complement columns is therefore sufficient on each side. For 3311
we also allow the [fixed unit charge](seven-local/W-TREE.md) of
torus (2,2,1,1): opposite zero-weight spin labels give a unit sum.
The source peaks at 14, so a complement peaking below 14 is impossible.

[Construction](ten_seven_trees.rs) uses the row and Casimir moments,
checks archived graphs when present, and works modulo 65521 with
unit denominators. The 11 graphs certify a lower bound only: no
other spectator is charged to r_ij. Nodes, loops and edge pairs are
zero-based; each tree records type, root, vertex mask and edge mask.
Ignore the diagnostic "required" field of [the log](ten_seven_trees.log):
the diagnostic tested deletion of absent bits too. It was never used
to build trees. The [second calculation](ten_seven_tree_verify.rs)
uses the expanded cubic B^3-11B^2+3B+135 at 1009, records minimal
hit masks separately, and verifies that every tree covers such a mask.
It checks connectivity, the root loop and edge counts. Graph formulas
and the original rank rays are common inputs to both checks.

## Ledger

Starting with 3465 supports in [SEVEN-LONG](SEVEN-LONG.md),
[apply](ten_seven_apply.rs) appends the 370 tree rows to the dual
price list. The [certificates](ten_seven_apply.log) index that list
before filtering. The [checker](ten_seven_tree_verify.log) rebuilds
each used tree price column by column, including spectator counts.
Each of 2204 nonnegative combinations includes a positive coordinate
unit yet is nonpositive on every original rank ray. The checker
rejects a planted increase of a coordinate on every certificate.
All checks use Rust 2021 with overflow checks on.

**1261 seven-type supports remain undecided by this test.** They are
not examples. The separate all-pairs job is not used. This proves
neither a strict reduction nor irreducibility modulo gauge.
