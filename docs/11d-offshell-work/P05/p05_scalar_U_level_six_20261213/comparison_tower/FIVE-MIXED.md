# Five-type necessary tests

Continue [TOP-FOUR](TOP-FOUR.md) in exactly its free-deletion category.
These cuts are for the **entire** five-type support, not a five-type
subset of something larger. The counts are not evidence of existence.

1. [Two orders of the sign clauses](ten_five_clauses.rs) from
   FOUR-LISTS on 988455798 supports give the same [3746 lists](ten_five_clauses.log).
2. [Cone test](ten_five_rank.rs): 1871 lack the necessary height
   neighbour; 1514 fail ordinary, 198 monochrome, 74 slope-transfer
   and 11 conditional constraints. In five coordinates the crossing
   rays of a two-face share three independent active normals, found
   by integer elimination. [78 lists](ten_five_rank.log) remain.
3. [Mixed inequalities](ten_five_mixed.rs) and the four full
   [two-branch rows](ten_global_cuts.log) leave [25](ten_five_mixed.log).
   Use all opposite-sign pairs to intersect with a new halfspace;
   redundant rays do not affect these tests.
4. [Hook chains](ten_hook_chain.rs) cut five more by diagonal or
   pair constraints and eight by a shared-kernel test, leaving
   [12 supports](ten_hook_chain.log). Ray entries with zero coordinates
   are only limits. In particular a forced zero on any coordinate
   rejects a list, not a boundary ray in isolation.

## Inequalities in step 3

Write p_R, d_R, u_R=p_R+d_R for multiplicities in P, Delta and U
from TOP-FOUR. Write s,z,w for copies of S,Z,W at the top. All top
multiplicities must be nonnegative. Each top trivial copy requires
an S on both sides by the unit-label test, so u_S is at least twice
the top trivial multiplicity. For transfer rank at least r on
multiplicities from R to L,

    u_R + u_L >= 2r.

Indeed each cross sum of kernels is bounded by p_R+p_L-r by
orthogonality; apply (1) in TOP-FOUR. Include R=L. For consecutive
exterior grades j and min(4,j+1) count s, also z for j>=1, also w
for j>=2 by the nonzero gamma transfers. On S tensor S this is
ordinary multiplication of blades.

At grades j=2,3,4 bound the sum of the two pure S kernel dimensions
from below by

    l_j = 2(s+z+w) - u_(G_j) - u_(H_j).

To see it, project away from the s copies. The transfer to H_j is
zero on them and has rank at least z+w on the rest. Each projected
kernel has dimension at most p_(G_j)-s-(z+w) plus the codimension
of the opposite H_j kernel. Subtract the two bounds from the total
kernel lower bound. This allows other top types. By the pure S direct
sum and transfer into grade 4 as in TOP-FOUR,

    l_2 + l_3 + l_4 <= 2s,     l_3 + 2 l_4 <= 2s.

## Hook and diagonal transfers in step 4

The transfer S to S is invertible on multiplicities. By reciprocity
only G_j can contribute such copies, once each. Embed S by the array
of all grade-j gamma products on a spinor. Compressing gamma_i gives
(-1)^j (9-2j)/9 times gamma_i by counting blades containing i.
Thus d_S >= 0.

In S tensor Z the hook H_j can transfer only to G_j, adjacent hooks
and, for j=4, itself. Symmetry gives the G_j term from the independent
blade check already made. Subtract it and the preceding hook from
9 dim H_j to find the next transfer, itself at 4. All four norms are
positive. [Control](ten_hook_control.rs) also checks the Casimir moment
and the diagonal signs; [values](ten_hook_control.log) use units of
1/1920. Thus use r=z on the hook chain in the pair inequality.

## Shared kernel

Suppose the top has only S and Z with z>0, and d vanishes on all
four hooks and G4. On the hooks p=z throughout. Both kernel dimensions
sum to at least z at each node, and each cross sum between consecutive
nodes is at most z. Thus all these inequalities are equalities.
The self-transfer at H4 makes its two kernels exact annihilators;
the consecutive transfers propagate these same two subspaces of the
z-space and its dual to every hook. All maps act on the same copies
of Z by nonzero scalars on multiplicities.

G4 self-transfer is invertible on both S and Z, so there too the
two kernels are exact annihilators for that diagonal transfer. Any
line in the common forward hook kernel is also in the **pure Z**
part of the forward G4 kernel: the H4-to-G4 pairing says its pure
Z insertion annihilates the opposite G4 kernel, and the diagonal
G4 transfer on Z just rescales this insertion. Likewise on the dual
side. At least one side has a line.

Restrict to this top Z line on that side. Its first image can have
only G1,G2,G3. Choose a unit charge q fixed by the one-parameter
torus (3,-1,-1,-1): the two opposite all-equal spin weights pair
nontrivially, so their sum after rescaling works. But Z has weight
12 on that torus, e.g. (3,-1,-1,-1) in doubled coordinates, while
G1,G2,G3 have respective maxima 6,8,10. The charge cannot inject.
The transposed argument uses the dual torus and the same maxima.
This is not a dimension-only argument: those three types total 129,
one more than the 128 required. Including G4 restores weight 12.
The control checks all four maxima.

[Independent elimination](ten_strict5.rs) uses strict
Fourier-Motzkin, including direct alternating differences of D4
weights instead of the triangular inverse. In the latter inversion
multiply the D4 numerator by the four short-root denominator factors:
at a dominant B4 label, test each adjacent shift of that label plus
D4 rho, re-sort with sign, killing ties. On these nonnegative
coordinates the paired last signs give coefficient one, not two.
[It matches](ten_strict5.log) all 78 and then all 25 support
decisions by counts and the final 25 by IDs. It does not
independently check every cone ray.

## Removing three singlet-top cases

The [singlet inequality](FREE-1121.md) also eliminates the following
ordered supports from the 12 above:

    12,7,4,3,1       42,27,8,7,1       104,77,29,20,9

Their highest X is respectively the symmetric traceless square,
cube and fourth power. Its next layer two units down is the
eight-vector, which adds no G3 or G4. The adjacent label has
spinor tail alone, and none of the remaining labels supplies G3
or G4 in the second layer. The first list's 4,3 tails are 28,8;
the other lists have no label at n-2. The top multiplicities are
bounded by 15,9,5 respectively by the incoming character, all
strictly below 16. Thus the same two-grade contradiction applies.
Nine five-type supports still need tests. Larger supports are not
covered by the count.
