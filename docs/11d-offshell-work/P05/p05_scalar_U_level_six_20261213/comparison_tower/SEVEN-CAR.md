# Two compulsory hooks from an isotropic charge

Continue [SEVEN-77](SEVEN-77.md) in the strict equivariant
[free deletion](FREE-DELETION.md) problem in characteristic zero.
The following argument uses derivatives of the actual free quotient
at the momentum origin. It does not differentiate an action on its
associated graded. It removes four of the remaining ten supports.

## From a top kernel to the opposite joint image

Write Wj for the layers at doubled heights m-j. The halves X and Y
lower and raise, respectively. Fix a transverse spinor q, and put
Q=X(q). Take the derivative D_i of X(q) in a transverse momentum
direction i, and E_i(b) of Y(b). Work in an equivariant frame at
the origin, available by reductivity on the first neighbourhood.
The differentiated strict brackets are

    {Q,D_i}=0,    {Q,Y(b)}=0,
    {Y(b),D_i}=c_i(b) I - {Q,E_i(b)},    c_i(b)=k B(b,gamma_i q).

Here k is the common nonzero transverse convention factor. The first
identity uses the longitudinal-only square of the lowering half,
not a vanishing spinor bilinear in every direction. D_i and Y(b)
raise by one. On ker Q / im Q these operators anticommute up to
the displayed scalar. If alpha in W0 is killed by Q, it is also
killed by Y. At top height **there are no Q boundaries**, so

    Y(s)Y(r)D_i D_j alpha =
        (c_i(r)c_j(s)-c_j(r)c_i(s)) alpha

literally. Thus the joint Y-square image contains
(gamma_i q wedge gamma_j q) tensor alpha, using the spin pairing
to identify duals. Its projection rank is the corresponding pure
two-letter rank on the indexed dual. This argument requires no
homotopy choice on the wave and no claim of exactness for isotropic
q. The ordinary fixed-label exactness used elsewhere is for nonzero
square only.

## A common witness

Suppose a G3 top line has only V0=S and V1=Z first channels.
Here Gj denotes a transverse j-form and Vi a gamma-traceless i-form
spinor. Use split axes 0 through 3 for creation, 4 through 7 for
annihilation, and 8 for parity. Take

    q = mask 0 + mask 14,       alpha = e4 wedge e1 wedge e6.

The spin metric pairs complementary masks with sign
(-1)^popcount(mask & 10). The square of q is zero. All contractions
gamma(i_v alpha)q vanish: terms retaining axis 4 kill q since
it lacks bit zero; gamma1 gamma6 kills the vacuum and on mask
14 duplicates bit one. The projected vector-spinor and the spinor
trace both vanish. These are the two low Clebsch maps, each unique
up to scale. Thus Q kills alpha on **every** such line.

For a triple T and spinors r,s use the two alternating probes

    B(r, gamma(v wedge i_v T) s),
    B(r, gamma(v wedge i_w i_v T) s).

The first is a symmetric traceless read for null v, type H1=4000.
The second is a hook read, H2=4200: v tensor (v wedge w) has
zero alternation and traces for null perpendicular axes. Use v=e0
and w=e5. Normalize contractions with twice the split metric so
the mate pairs to one. On T=alpha the two blades are 016 and 06.
Take (i,j)=(2,5) and (7,5), respectively. The right spinor is
mask 12; the two blades give masks 11 and 9, paired with masks
4 and 6. The answers are **1 and -1**. The [exact reader](ten_car107.rs)
also checks the Clifford and transpose identities, all nine
contractions, reversal, repeated labels, and an alternating matrix
unit expansion [log](ten_car107.log). Overall bracket normalization
multiplies both reads by the same nonzero square. The joint image
therefore has at least one of each hook **per independent short G3
line**: the constructed tensors have the chosen top multiplicity
vector as a separate factor.

## Tight upper spinor-form slots

[Column and cone check](ten_car_faces.rs), [ledger](ten_car_faces.log):
for both 107 lists and the 45,44,42 list, the top consists of t G3
and possibly scalars. For 45,44,43 there are t G3 and g G2 with
g=x43 positive. V3 and V2 have capacities t and t+g, respectively
(g=0 in the first three cases). There are no other first channels
besides S,Z. All these character identities hold on every recorded
rank ray, hence on the necessary cone. Only the top and first
descent are used here; the next-layer rotations are counted below.

Both high channels are tight by zero product and the nonzero
[loops](PF-LOOP.md). Their forward and opposite kernels are exact
annihilators. The V3-V2 edge acts on the G3 species alone. Thus
the V3 kernel inserts into the V2 kernel and projection back
to G3 lies in that V3 kernel: pair with the opposite V2 kernel
and opposite V3 kernel, respectively, using the scalar nonzero
G3 blocks. This splits the V2 kernels by species. No indexed dual
G3 or G2 line can miss both high channels: the three-letter
vanishing in [FORM-TOPS](FORM-TOPS.md) would end its descendants
at height at least m-2>3, above the head. Hence the dual uses
both high channels fully and all forward lines are short.

## Three hook deficits

For the three lists without G2 the G3 first image is precisely t Z,
and the forward second image from it includes t H1, by the three-form
orientation of FORM-TOPS. The scalar top does not affect that proof:
the alternating row on one G3 line uses the identity return on
that line; the scalar first image is S, and its second image lies
in Alt2 S. The fixed-label projection to Z sees no scalar.
The dual G3 uses the full first space S tensor G3, by gamma
transfers from the forward misses, including the V0 loop and
the V0-V1 edge. With scalar spectators the V0 kernel on the
dual projects trivially to G3 by that loop; no pure scalar
line can miss its only first channel by unit-label injectivity.

Write z for the Z capacity. The two hook capacities sum to 2z:
neither vector times G3 nor the vector descent of a scalar
contributes. The costs are as follows.

* The mixed composite has rank t on each hook. Joint raising
  fills the label tensor top; swap and projection onto the
  forward Z then fill the single path to each hook per copy.
* The first spare quotients contain z-2t copies of Z. No S
  contributes to the hooks. The edge H1-H2 is nonzero on Z by
  [adjacency](ADJACENT-BLOCKS.md). Pair the two reduced kernels
  across the edge in both directions by [DESCENT](../compensator/DESCENT.md):
  subtract first-image terms to lift the kernels to literal
  zeros, then differentiate the mixed bracket. The two crossed
  rank sums are each at least z-2t. No hook loop is assumed.
* The pure costs are at least t forward and 2t dual by the two
  hook reads above. Spare costs are modulo these images; the
  mixed map factors through the annihilator quotient for the
  enlarged images as in [SPIN-SWAP](SPIN-SWAP.md).

Thus 2z >= 2t + 2(z-2t) + 3t = 2z+t, impossible.

## The fourth list: an independent 21

Only 45,44,43,28,27,19,18 remains in this argument. For a unit
spinor the stabilizer Spin(7) sees 9=1+8, S=1+7+8 and
Z=8 tensor S. It sees one 21 in each of G2 and G3, none in
S and one in Z. Fixed-label injection on all the 21s forces
the Z multiplicity maps from the two top species to be jointly
injective. In particular project onto one marked forward G2
copy of Z killing all contributions from G3.

Use [the marked two-form argument](SEVEN-MARKED.md). The whole
two-letter image of that G2 line consists of fixed-charge cycles.
Preimages lie in ker Y by anticommutation and unit injection at
the top, hence in S+Z because the dual uses both high channels.
The fixed-torus exclusion of G4 applies, and the signed-mask
bound on the line is 54. But the projection of the boundaries
from the top to the marked Z has dimension at most 36: only
G2 contributes, through a single Clebsch map. Exactness forces
rank at least 128-36=92 on this Z, a contradiction.

[Six remaining supports](ten_car_faces.log) are not positive examples.
No new wave, vertex-cohomology or general irreducibility claim follows.
