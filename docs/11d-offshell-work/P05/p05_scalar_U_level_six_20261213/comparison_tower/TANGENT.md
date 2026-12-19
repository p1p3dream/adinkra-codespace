# Two Cartan second rows suffice jointly

Keep the projected Cartan differential G=D_3(B) of
[CARTAN-MOVING](CARTAN-MOVING.md) and only use further output
coordinates that factor through it. In the second derivative
inventory [ORDER2](ORDER2.md), assume **both** the 302016 and
274560 projections of c G occur separately. The image is then
isomorphic to im G, and in particular not free at zero. This does
not use or decide either individual projection.

Over the fraction field take w=G f killed by both rows. The tensor
of first spinor derivatives of w belongs to spinor tensor B_4.
Its B_5 multiplication is already zero by the complex identity.
This removes the 151008. The two rows remove the constituents with
one and two signs lowered from the top. Everything left has maximum
sum of doubled weights at most 19, since the initial sum is 25
and at least three signs have lowered. The same bound holds on
the dual by B5 symmetry.

Evaluate the B_4 coefficient at the highest Cartan spinor line x
in the spinor **point** space (not the coordinate space). This
functional has doubled sum 20. Contracting also with any spinor
s with at least three occupied bits adds at least one more.
These test tensors therefore annihilate every remaining constituent:
on the value w(x), all corresponding c(s) vanish. The statement
holds at every rotated x with the correspondingly rotated s,
because the space of allowed derivative tensors is rotation-stable.
It does not require fixing the momentum under that rotation.

Among these s take 012 and 034. In the vector bilinear the component
tested by annihilation in mode 0 is nonzero: 034 becomes 34,
complementary to 012. Thus the anticommutator of the two c operators
is a nonzero scalar in the momentum fraction field. The same holds
for each fixed rotation. It follows that w vanishes at all Cartan
points; these evaluations span the dual of B_4, so w=0. The two maps
have equal generic kernels, hence equal kernels over the domain.
The argument needed three-bit letters: with only four and five
bits every vector pairing vanishes by weight. [Integer check](tangent.rs)
and [output](tangent.log).
