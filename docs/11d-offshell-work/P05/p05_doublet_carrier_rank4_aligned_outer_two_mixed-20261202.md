# P05: Mixed probe responses on nonzero aligned outer rank two reduce to finitely many lifts

Scope: fixed c=0, total and visible rank four, original graph ranks (1,1), nonzero common middle, augmented ranks (3,3), and outer projection rank two over H, the kernel of the common middle covector. This treats the middle-to-outer response ranks (1,2) and (2,1), not the original mismatch ranks. Let E be the outer projection of H. The common TN intersection is one line.

## Fixing the outer plane

The response-rank-one side forces the aligned quartic because E contains that side's kernel generator k. On one lift of k, its two outer channels already span a two-plane in the graph-plus-middle-probe columns. This follows from the literal unit two-minor and does not depend on the TN lift or invisibles.

The TN line supplies a nonzero pure-outer row on each side. Projecting the three-dimensional augmented row space to graph plus middle therefore has rank at most two. On the response-rank-one side it must equal the two-plane from k. Its annihilator supplies one linear equation from each outer channel. These two equations are independent on the four physical outer amplitudes. They fix E exactly and also constrain the full visible plane's outer projection to that same E. The checker verifies the resulting response ranks 1 and 2, with joined rank three. On both sides the projection to graph plus middle has rank exactly two. Its graph-zero middle direction is consequently a line.

## Forcing zero TN middle deviation

On the response-rank-two side the graph-zero probe slice projects isomorphically onto its two-dimensional outer response. Hence its TN middle row, which has no outer component, vanishes. Write q for the common TN line generator. With this deviation zero its two outer readouts are the literal TN maps applied to q, and both must lie in the fixed response two-plane.

Suppose the response-rank-one side has nonzero TN middle deviation. Its graph-zero probe slice would then contain a nonzero pure-middle row, so its entire outer projection is the fixed response line. Its deviation must be a scalar times the fixed graph-zero middle direction. The two corrected outer rows must lie in that response line. Together with the response-rank-two side this gives ten homogeneous equations in the six coordinates of q and the one deviation scalar. The literal coefficient rank is seven in both orientations over the irreducible aligned quartic field. There is no nonzero q in this case.

## Two possible TN lines per graph root and orientation

With both deviations zero, the outer TN rows on the response-rank-two side still must lie in its fixed response plane. This leaves a two-dimensional space of possible q. Moreover, the graph-plus-middle projection of the augmented row space has rank two, so its pure-outer subspace is one-dimensional. The two outer readouts of q must be dependent. In their two plane coordinates the determinant is a nonzero binary quadratic with nonzero discriminant and nonzero value at infinity, on each orientation. Thus each of the four graph roots leaves exactly two projective TN options in this **necessary** test. The full lifted plane, shared metric and restricted-core equations are not decided.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_aligned_outer_two_mixed.py) · [Pinned planes and polynomial coefficients](p05_doublet_carrier_rank4_aligned_outer_two_mixed-20261202.json).
