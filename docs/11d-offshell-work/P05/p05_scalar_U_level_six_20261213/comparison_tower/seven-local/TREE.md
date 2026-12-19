# Mixed-spectator edge ranks do strengthen the rooted tree price

**Yes for the edges.** Let the distinguished pure top multiplicity be T with dimension t. In each node i identify its copy of T inside the whole input multiplicity space P_i of dimension p_i, with dual copy T*. Let u_i be the next-layer capacity. Write A_i,D_i for the full forward and opposite first kernels. Use the standard two conditions:

    dim A_i + dim D_i >= 2p_i-u_i,
    D_j annihilates F_ij(A_i).

Here F_ij:P_i->P_j is a multiplicity transfer obtained from the mixed derivative. Use a transfer in each direction of the tree edge. Each transfers the marked pure T by a nonzero scalar in the common multiplicity marking, and its transpose does the same on pure T*. This is what permits propagation of the pure spaces despite arbitrary spectator mixing in the actual kernels. The root loop also has this property. For self-adjoint gamma blocks, the two directions have the same transferred spectators and the same rank r_ij. More generally the bound uses rank F_ij + rank F_ji instead of 2r_ij. No equality of their nonzero scalar values is required.

Assume that on each side every nonzero pure T line must hit at least one node of R. Then for any spanning tree rooted at r with the indicated loop,

    t <= (u_r-t) + sum_(tree edges i--j)(u_i+u_j-2r_ij).

The root term can instead be t minus the sum of its two actual pure-kernel dimensions. Do not in general replace the t subtracted at the root by the entire root-loop rank.

## Directed edge loss

Grow the rooted tree in parent-first order. Let A,D be the current intersections of the **pure** T and T* parts of the kernels over the already joined nodes. To attach j with parent i, the edge relations provide two ambient spaces inside P_j and P_j*:

    Q = Ann(F_ji^* D_i),       Q' = Ann(F_ij A_i).

The new node's A_j is contained in Q and D_j in Q'. Moreover the old pure intersections A and D are contained in Q and Q' respectively. For a nonroot parent i, this follows from its previously joined parent k: A is contained in the pure part of A_k, so the k->i edge makes D_i annihilate A in its T component. Likewise D is contained in the pure part of D_k, so i->k makes D annihilate the T component of A_i. Transport to j in either direction only rescales those pure T components. If i is the root, use its T loop for these same two statements. This predecessor step is essential; no assumption that a node's full kernels split across spectators is made.

Thus the two losses in passing to A intersect A_j and D intersect D_j are bounded by codimensions in the common ambients:

    loss_A <= p_j - rank(F_ji^* restricted to D_i) - dim A_j,
    loss_D <= p_j - rank(F_ij restricted to A_i) - dim D_j.

Their sum is at most u_j minus the two displayed restricted ranks. Rank-nullity on the parent gives

    rank(F_ji^* on D_i) + rank(F_ij on A_i)
      >= dim D_i + dim A_i - (p_i-rank F_ji) - (p_i-rank F_ij)
      >= rank F_ji + rank F_ij - u_i.

So the loss on this edge is at most u_i+u_j-rank F_ij-rank F_ji. In the symmetric case this is precisely u_i+u_j-2r_ij, crediting every transferred spectator. The actual restricted ranks can give a better price if known.

At the root the initial sum of the pure kernel dimensions is at least (dim A_r + dim D_r) - 2(p_r-t) >= 2t-u_r. At completion the pure intersections are zero on both sides by the hit condition. Paying for their entire loss proves the stated bound.

## Scope and root caveat

In applying the bound, r_ij is the rank of a valid *single multiplicity transfer* (or a certified achievable common lower bound), not the sum of mutually incompatible rank tests. In the standard spectator-diagonal setting the transfer is the direct sum over the participating irreducible spectators, with each nonzero block a scalar times identity on its copies, so the sum of those multiplicities is legitimate. If forward and reverse ranks differ, add the two ranks as above. It is also essential that each selected edge and the root loop preserve the marked pure T and be nonzero there; a large rank supported on spectators alone does not propagate the pure intersections.

There is an elementary linear-algebra counterexample to discounting the root by all its spectators. Take a singleton with P=T+E of dimension two, t=1, u=2, and loop transfer identity of rank two. Let A=span(e_T+e_E), D=span(e_T^*-e_E^*). They are exact annihilators, meet the capacity with equality, and have zero intersections with pure T and T* respectively. They satisfy the pure hit condition, but a root price u-rank(loop)=0 would require t<=0. This demonstrates the mixed-kernel issue in the abstract first-layer argument, not a counterexample to the edge price or a construction of a strict quotient.

No computation or inventory was used.

For the multiplicity-free charge channels of FIVE-MIXED/SIX-GRID, there is no extra simultaneous-choice obstruction: compressing the mixed bracket with charge-axis and source/target irreducible test vectors gives a linear family of diagonal spectator scalars. For each transferring spectator its scalar functional on that family is nonzero. Over the characteristic-zero field a single linear combination avoids the finitely many scalar-zero hyperplanes. The mixed annihilation conditions are linear in that choice and remain valid. This realizes the full sum of transferred spectator multiplicities in each direction.
