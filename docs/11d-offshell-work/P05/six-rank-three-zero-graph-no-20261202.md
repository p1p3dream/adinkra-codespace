# P05: The rank-three double-zero graph cannot meet the tensor cap

For the fixed c=0 return maps, there is no rank-three solution with both original mismatch ranks zero. This conclusion uses the **raw combined mismatch** of the [22-square](p05_doublet_carrier_rank3_probe_square-20261202.md), not the projected escape against the smaller square. It places no prior restriction on the rank or inertia of the original core.

Write the visible factor as TN P, with P a 6x3 matrix of rank three. The raw middle probe matrix is a nonzero scalar times the 3x2 deviation D of the invisible coordinates from their pinned value. Put d=rank(D). On the four outer probes, the raw mismatch adjoint is the stack of two 3x4 matrices
[
 P^\dagger A+D W_0,\qquad P^\dagger B+D W_2 .
]
The middle and outer matrices have disjoint channel and probe supports. Thus d plus the rank of the outer stack is the combined mismatch rank and cannot exceed two. The two maps A,B are injective from four to six dimensions; their joint image spans six. The two projections of ker[A,−B] are complementary two-planes in the four probe coordinates.

**First force d=0.** Quotient the three output coordinates by im D and denote the quotient times P† by F, of rank 3−d. For d=2 the outer stack must vanish; this would give F[A,B]=0 despite [A,B] being surjective. For d=1 the stack [FA;FB] has rank at most one. Its right kernel contains a three-plane K. The three-planes AK and BK both lie in the four-dimensional ker F. Their intersection has dimension at least two and hence equals the entire intersection of the images of A and B. Both preimage two-planes must then lie in K. They are complementary in four dimensions, which is impossible.

**Then force the projective curve and the zero restricted core.** With d=0 the outer stack is [P†A;P†B] and has rank at most two. It cannot have rank at most one: two three-planes AK,BK in the three-dimensional ker P† would coincide, whereas the full images of A,B intersect in only two dimensions. Thus the combined mismatch has rank two. The literal rank formula for the 22-square is 5+2 times combined mismatch rank plus the rank of the core restricted to its kernel. The cap nine forces that last restriction to vanish.

The entire middle channel belongs to the combined kernel. This gives zero middle core and fixes the inverse metric as 2P†G11P. By the [preimage-plane calculation](six-zero-graph-required-escape-20261202.md), ker P† now has the form span(Ax,Ay,Bx), where Ax=By and x,y depend linearly on a nonzero projective pair η. This calculation requires only the raw outer rank bound, not any hypothesis on the original outer core.

**Contradiction.** Use the [two annihilating rows](p05_doublet_carrier_rank3_tn_no_zero_escape-20261202.md) f(η),g(η). Both kill ker P†, so each factors through P†. The first also kills A, the second B. Consequently their corresponding channel covectors, supported on the first and last outer channels respectively, annihilate the raw mismatch adjoint. Their adjoints belong to the combined kernel. The zero *restriction* of the core to this kernel suffices to make all four mutual pairings vanish; the covectors need not annihilate the whole core. With the metric fixed by the middle channel, these pairings are given by a verified invertible 4x4 linear map of the entries of ηη†. This forces ηη†=0, contrary to η nonzero. There are no exceptional projective points.

The ordered pairs (0,1), (1,0), and (1,1) at rank three are not covered. Nor is this a statement about other ranks or rosters.

[Exact checker](../../../scripts/offshell11/p05_six_rank_three_zero_graph_no.py) · [Certificate](six-rank-three-zero-graph-no-20261202.json)
