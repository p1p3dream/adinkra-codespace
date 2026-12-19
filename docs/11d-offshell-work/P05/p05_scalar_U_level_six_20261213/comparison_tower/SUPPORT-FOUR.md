# A strict free deletion requires at least four transverse types

Under the [ordinary incoming hypotheses](FREE-DELETION.md), let C
be a nonzero, Spin(11)-covariant, even, all-32-charge quotient of N
free at the momentum origin, with or without a grading. Write its
non-null stabilizer character as F tensor X. F is the Clifford simple,
and the support of X counts a transverse Spin(10) type together with
its diagram conjugate as one. Then

    |support(X) modulo conjugation| >= 4.

This counts distinct types and imposes no search bound on their
multiplicities. It is not a construction or an assertion about all
gauge presentations. The discarded C is not the retained field
module, the nonzero-null wave space, or any zero-momentum cohomology.

## Coverage

[SPARSE-SUPPORT](SPARSE-SUPPORT.md) eliminates supports of size one
and two. From 748660 triples, 32 pass the first necessary sign screen.
Besides the polygon computation there, a separate [extreme-ray check](ten_dual_sparse.rs)
uses just ordinary inequalities, spinorial absent-parent tests and
the scalar trace identity. The cone lies in the nonnegative orthant;
each nonzero extreme ray is an oriented cross product of independent
active normals. A nonnegative linear form vanishes identically exactly
when it vanishes on every such ray. Apply a conditional equality only
if its premise holds on all these rays, then rebuild the cone. Drop
a list if some coordinate or the sum of both head multiplicities is
forced to zero. [Counts](ten_dual_sparse.log): 20 fail ordinary tests,
five more the absent-parent test, two more the scalar test, leaving
exactly the same five cones. [MONOCHROME](MONOCHROME.md) eliminates
four, leaving (28,27,8).

## The last triple: transfer of rank between two branches

Write a,b,c for the positive multiplicities of 53111,51111,33111,
respectively, including conjugates. Use doubled orthogonal weights.
Ordinary inverse branching at the vertex gives

    m(40000) = a - 2c,     m(75553) = a,     m(55553) = c.

In particular a >= 2c. Take a unit formal ray tv and restrict the
invariant charge word f(tv) to each Spin(10) multiplicity space.
The centered exterior degrees of the generic Clifford character are

    stabilizer weight       degree 0         degree 2      other
    nu = 75553                  0                a            0
    mu = 55553                  a                c            0.

By semisimplicity over the Laurent field the nu block is exactly
2t I, not merely of trace 2ta. Interlacing puts one copy of nu
in each copy of the Spin(11) parent R=75553. These exhaust nu.

Lift a Spin(11)-equivariant vertex frame to first order by splitting
modulo the square of the momentum ideal. Reductivity suffices, and
the basis extends to a regular Spin(10) frame on the ray. In this
frame f0 on R is zero by the nu identity and Schur's lemma. The
diagonal derivative on R is one multiplicity matrix times a single
vector operator by [PFAFFIAN606](PFAFFIAN606.md). Normalizing that
operator at nu fixes the matrix itself to 2 I_a. Each R also
contains mu once. Therefore its mu diagonal block is

    t · 2 P(mu)/P(nu) I_a + O(t²) = (26/15) t I_a + O(t²),

since P(mu)=27027 and P(nu)=31185. Its determinant has a nonzero
leading coefficient of order a. This submatrix alone forces rank
at least a over the Laurent field, irrespective of either mixing
block or the behaviour on the remaining copies of mu. But the
generic mu block has rank exactly c, by its displayed spectrum.
Thus a <= c, contradicting a >= 2c with c positive.

No diagonalizability is used at the origin. The argument is local
in momenta; changing the equivariant frame does not alter the
diagonal derivative there, since f0 kills this entire isotype.

## Independent controls and scope

The [forward spectral bank](ten_axes.log) and [ordinary rows](c1_prices.log)
are checked by an [opposite exterior enumeration](ten_two_slope.rs)
using the Weyl numerator at the two literal branches and 32 adjacent
differences at each of the three parent weights. [Output](ten_two_slope.log)
checks all counts separately for each type. A two by two boundary
model with slopes 0,2 and diagonal 26/15 shows why rank one is
possible at a=c in the local matrix problem alone. It detects all
eight individual omissions or sign changes. No counts in the
bounded component diagnostic are needed for the proof.

The rank argument persists with additional columns only if the
parent, slopes and bounds used here still hold. It is not monotone
under arbitrary additions. This does not decide strict 11D off-shell
irreducibility modulo gauge, and does not alter the 256 nonzero-null
states, ordinary 583 origin dimension, 329273 matched defect, or
ordinary +2 versus raw -4 normalization.
