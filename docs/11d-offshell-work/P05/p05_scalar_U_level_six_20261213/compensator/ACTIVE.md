# Necessary active-space test for homogeneous saturated scalar kernels

Continue [the width test](KERNEL.md), not the ordinary-parameter problem.
The same hypotheses are needed, including saturation, homogeneity and
freeness of the proposed kernel C at zero. Of 141 residual inventory
vectors there, this eliminates **23** more. The other 118 have not been
shown to occur.

Consider only the 36 survivors with largest right weight 8. The extremal
generator argument forces some nonzero combined weight zero on the
nonzero-null fibre, injected into the full scalar. Let a and r denote
the active and radical 16-planes. In PBW coordinates the only variables
of weight zero are the a letters and the one momentum coordinate in
their square. All other weights are positive. A nonzero vector of this
fibre weight lifts to a polynomial of weight zero in C: take the weight
component of any lift, since the point is fixed by the combined torus.
In particular the **same** expression in the active algebra occurs at
a non-null momentum in this two-plane with the a-square fixed. There is
no specialization of an inverse momentum here.

At this point both halves are nondegenerate. The left Clifford order
becomes End(A tensor A) with A the 256-dimensional active simple, and
the first half acts as End(A) tensor I. The simultaneous transverse
Spin(9) acts on each A as 44 + 84 + 128. A left ideal is specified by
its row space N. The nonzero active expression b tensor I supplies
row(b) tensor A* inside N. Taking the transverse span, N therefore
contains D tensor A* for at least one of D=44,84,128, each self-dual.
Also the connected complex Spin(10) stabilizer interchanges the two
half spaces: at a normalized rest point reverse the distinguished spatial
axis and one transverse axis. This swaps the two Clifford subalgebras
as graded factors up to a change of transverse frame. In a tensor
realization the second odd action has the grading operator on the first
factor. The graded swap has just the parity sign on homogeneous factors;
each D has definite parity. The transverse orthogonal change acts by
an inner automorphism on Spin(9), and the two spin lifts differ only
by scalar. Thus the exchanged subspace is A* tensor D. Equivalently use
the action on b tensor I separately for its even and odd parts, using
the central spin sign. No invariant bilinear identification of the
off-shell module with its dual is needed.

Consequently the missing generic character, restricted to Spin(9), must
fit inside (A-D) tensor (A-D). This is stronger than merely fitting inside
(A-D) tensor A. It uses neither a choice between repeated levels nor
numerical ranks on untested momenta.

[Direct product decomposition](bottom.log) and [independent shifted
Weyl fold](active_audit.log) agree. The latter branches the omitted
Spin(10) character by interlacing, accounts separately for self-dual
and conjugate levels, and builds the three allowed products from
symmetric traceless vectors, exterior triples and gamma-traceless
vector-spinors. Both find 23 impossible, two allowing only 44, eleven
allowing all three choices. [Residual indices](lane.log) are zero based
in [the level table](../mixed/sieve.log); an index means not all copies
are present. Other rows in the diagnostic tables are not exclusions:
the weight-zero premise has only been forced for right weight 8.
