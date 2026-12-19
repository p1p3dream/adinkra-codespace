# Checks on the rational polynomial decision

Supplement to the scoped [ACTUAL117](ACTUAL117.md) and
[review](review-actual117.md). Here irreducible over rational T means that
there is no proper invariant saturated submodule of intermediate
generic rank over rational T, for Spin and the 32 charges together.

## Exchange, not just a pair of equal dimensions

Work even over the field of rational functions of all eleven p's.
The transverse quadratic space at the generic point is the
orthogonal complement of p, of dimension ten. Its discriminant
has square class a constant times p², by orthogonal direct sum.
This is nonsquare: the quadratic polynomial is prime over rational T
(rank eleven), and its valuation in that class is odd. Splitting
the coefficients by a constant extension alone cannot fix this.

After passing to a geometric frame, a Galois element reversing
the transverse volume induces the type D5 diagram involution.
Indeed its orthogonal frame change has determinant -1; modulo
SO this is reversal in one axis, which exchanges the last two
spin nodes, or negates the last orthogonal coordinate. There is
no compensating character twist on stripping the full matrix
algebra of charges. The implementing Spin(10) action on a
geometric Clifford simple is unique up to a character by Schur,
and the connected semisimple group has none. Thus the two
summands of the [marked cyclic inventory](../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md)
really are exchanged as joint types. The geometric summands are
inequivalent and occur once each. A rational invariant subspace
is a Galois-stable sum of them, hence zero or full. The
norm-shell argument in ACTUAL117 gives the same result.

Both 560s are spinorial. The normalized central volume in
[INVISIBLE117](INVISIBLE117.md) consequently has the **same**
sign on both, not opposite signs. It separates the ordinary
parent, not this module. Conversely the ambient parity argument
does not rely on any 560 multiplicity calculation. In particular
there is no contradiction between saturated irreducibility here
and the universal reducibility theorem with ordinary gauge jump.

## Why the intrinsic kernel cannot see an ordinary field

The bound on the 13 first relations can also be read without any
highest-vector rank evaluations. In the established [tail model](../../p05_117_vertex_exact_thresholds_20261209/README.md)
the three tower bottoms have doubled first coordinates 4,3,2
and the ordinary shifts 3,4,4 are doubled shifts 6,8,8. Thus
4+6=10, 3+8=11 and 2+8=10, giving generator coordinates
10,11,10. The [linear strands](../../p05_117_origin_basechange_20261209/tor-inclusion.md)
give all minimal relations in relative degree one over the ambient
polynomial ring. Hence every relation type is in vector times
a generator type. Tensoring with the vector can lower the first
coordinate by at most two: alternatively by reciprocity, the
generator must occur in vector times the proposed relation type,
whose maximum first coordinate is at most that of the relation
plus two. This proves the lower bound 8 independently of which
relations have nonzero connecting images. In contrast the
ordinary metric has maximum 4, the form 2 and the vector-spinor 3.

The [coherent pair](ACTUAL117.md) has an actual specialization
map to ordinary H³ because d after inclusion is the composite
with S -> A⁴. The calculation above makes that map zero on the
intrinsic field kernel. Replacing S/mS by component testing in
A⁴ changes the kernel; the visibility obstruction then applies
instead. These are not two counts of the same thing.

## What happens in the larger mixed construction

This is an additional check, **not** a premise of ACTUAL117.
Use C for the [discarded free module](GLOBAL731.md), not the
matched cokernel. Its generic stripped multiplicity contains
exactly one copy each of the two 560s. Indeed the upper bound
in section 2 there is attained in total and is an upper bound
type by type. For (3,3,1,1,±1) interlacing gives the transverse
3111 once; 4000 and 2220 have wrong parity. The 3 in a
'need' row counts a B5 vertex type, not this stripped D5
multiplicity.

There is a way to see the ordinary wave inside this other module,
but not by the original deletion map. Work locally at the origin
and on the generic null trait. Use the explicit coinduced curl
endomorphism e of [STABLE-END](STABLE-END.md), section on the
off-diagonal arrow. Only that construction is needed, not a
classification of all endomorphisms. It carries W isomorphically
to W0 (count zero, not the ordinary physical simple W). For
the deletion pi, pi(W)=0 but pi(W0) is nonzero. To see the
latter, in the active matrix model take the radical volume
times the invariant contraction of the right Z* slot with the
height-three cubic Z. Multiplying on the right by the rows
|z><l| gives the trace of the identity on Z times the l* row,
up to the common nonzero ray scale. This follows by taking
a basis z_j with dual z_j* and summing z_j*(z_j)=128.
The invariant copy survives the incoming gauge by the
count-zero socle calculation there.

Consequently pi e on M is nonzero on the actual 256 via the
inclusion of ACTUAL117. It is generically injective by
joint simplicity: the target is torsion-free, so nonzero on
that fibre implies generically nonzero. The image therefore
spans precisely the 117 pair in C. Its saturation there contains
the entire resulting null simple on the trait, by factoring
the map through that saturation before specializing. This does
not identify the two integral lattices inside C, does not say
that e preserves the outgoing equations, and does not change
which wave the original pi kills.

For this last paragraph one may use the fraction field of the
completion exactly as in STABLE-END. The quadratic remains prime
there (the associated graded of the quotient is the domain given
by the initial quadric); its valuation is still odd. Equivariance
on jets gives the infinitesimal rotations. At the generic point
combine them with field coefficients to annihilate the momentum:
the resulting stabilizer Lie algebra acts linearly, with no
derivative of a section, on the base-changed modules. It is the
Lie algebra of the connected geometric little group. Thus the
same exchange and simplicity argument applies over this field;
a base change containing a square root of the norm would not do.
