# A transverse test using the symmetric part of the first jet

Continue the 62 [six-type lists](SIX-LATTICE.md). This argument
uses strict brackets and freeness at the origin, not homotopy or
a kinetic form. It tests the **deleted** quotient, not its kernel.

## Transfer graph

Suppose the top at first height m is a single transverse Spin(9)
type T with multiplicity t>0. Let S be the transverse 16. The
minuscule rule gives a multiplicity-free decomposition of S tensor T.
Write i for its summands, d_i for the multiplicity of i at height
m-1 minus t. Other types there need not be absent.

Use the compact real form on S with symmetric gamma matrices.
Write P_i for the orthogonal projections in this tensor product
and define the linear operator

    B(A) = sum_a (gamma_a tensor I) A (gamma_a tensor I).

On invariant endomorphisms its matrix in the P_i basis is
B_ij = b_ij / dim i, with b_ij the sum over a of squared norms
of the i,j blocks. The b matrix is symmetric. Its possible edges
are changes by one undoubled vector coordinate, or a loop if the
last coordinate is positive. By the [Casimir identity](TOP-FOUR.md)

    sum_j b_ij = 9 dim i,
    sum_j b_ij c(j) = (5 c(i)+4(9+c(T))) dim i.

In lexicographically increasing order the five graphs used below
have only one or two remaining edges per row, including loops.
In the two-edge case the Casimirs differ. Thus both identities
determine all entries; the code checks exact division by substitution,
and positivity. No assumed nonzero coupling is needed.

Let A_i and D_i be the forward and indexed dual first-letter
kernel spaces inside the t-dimensional multiplicity and its dual.
[The mixed derivative](TOP-FOUR.md) gives

    dim A_i + dim D_i >= t - d_i,
    A_i annihilates D_j whenever b_ij > 0.

Therefore d_i+d_j >= 0 on every edge. At a loop with d_i=0
the two kernels are exact annihilators. Along an edge between
zero-surplus vertices this propagates the same two subspaces:
both kernels at the neighbour are contained in their respective
subspaces and their dimensions sum to at least t. Thus on the
connected zero-surplus region reached from this loop, one side
has a nonzero common line. That line can use only the other
vertices for its first images. This includes the case of an empty
complement. The argument does not require injectivity of any
projection onto the spare copies.

## An obstruction on the remaining vertices

Insert this line at the top, and project back onto it by a
multiplicity functional evaluating to one. Compose the first
action X(v) with the returning derivative H(u) in the matching
null momentum coordinate, normalized so H(v)X(v)=(v,v)I on top.
This works also on the indexed dual. These height components
are equivariant by a transverse-equivariant choice of first-jet
frame. Regarding the two S labels as row and column gives an
invariant endomorphism A of S tensor T. It is supported on the
allowed P_i, because the first action vanishes on all others.
Polarization gives A = I + an operator skew on the S indices.

On Clifford blades of degree j=0,...,4 the eigenvalue of B is
(-1)^j (9-2j), by commuting a gamma past the blade. These 256
blades span End(S); only grades 2 and 3 are skew. Hence

    (B-9 I)(B-5 I)(B+3 I) A = 0.

If the polynomial matrix restricted to the allowed columns has
full column rank, A vanishes, contradicting its identity symmetric
part. This uses transpose in the label factor only.

## Ledger

[Graph and cone code](ten_grid.rs) intersects the existing hook
rays with all edge inequalities using all crossing pairs. It tests
only pure tops 2200,2220,2222,3311,3331. A forced zero inventory
coordinate rejects the support. A vertex is counted as zero-surplus
only if every remaining ray has zero there. Use just one connected
region. [Rows](ten_grid.log): seven pair cuts, ten profile cuts
(three empty complements), **45 lists pending**.

The first run wrote every graph and list row, then rejected a summary
line as an input list. The reader now requires an opening bracket.
The original log has no final totals line. The [separate closer](ten_grid_close.rs)
matches the 62 distinct IDs exactly, checks graph sizes, edges and
moments and expands B^3-11 B^2+3 B+135 I independently modulo
1009, instead of applying the factors modulo 65521. [All seven
nonempty minors](ten_grid_close.log) are nonzero. This checks
the profile ranks and accounting, not an independent rebuild of
the upstream cones. A pending row does not imply existence.
