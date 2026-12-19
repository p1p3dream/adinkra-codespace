# What changing the strict source coordinates can do to the wave

Use the complexified completed local convention of [the comparison](README.md)
and [MIXED](MIXED.md). Maps in this note are even, Spin(11)-covariant
and strict over the 32-charge order H. N is the ordinary incoming
module, not the standalone character. Two results:

1. Endomorphisms of N modulo maps through finite H-free modules form
   **just the scalar field**.
2. At the generic null point write W for the ordinary wave and W0 for
   the unique active simple with trivial compact multiplicity in
   radical socle count zero. There is a strict map e:N -> N taking W
   isomorphically to W0. Every strict automorphism acts on W by

       w -> a w + b e(w),      a nonzero, b arbitrary constants.

   All these possibilities occur. This describes maps *from* W, not
   the action on the rest of the fibre. In particular W is not
   characteristic under strict source automorphisms. The maps need
   not preserve the original outgoing equation.

## Stable endomorphisms

Let P_i be the minimal left H resolution in descending ranks
P_0,...,P_3 = 5632,517,32,1 with d_i:P_i -> P_(i-1). It is the
incoming free theta complex, identifying filled theta generators
with Gamma_(3-i) and suspending signs as in [OPPOSITE](OPPOSITE.md).
Write J for the charge radical (contains momentum). For the right
H modules E_i = Ext^i_H(N,H), [comparison section 1](README.md)
gives

    E_3 = k,   E_2 = 0,   E_1 = V + Sigma + exterior^2 V

as Spin types. Right multiplication by a charge on the Sigma
summand surjects onto the 55: V times charges generates Sigma,
and the symmetric two-charge momentum action on V generates
the 55. See also the [PBW pairing](../gauge_rigidity/LIFT.md)
identifying the underlying T Ext groups.

Lift an endomorphism to a chain map f on P. Use even equivariant
lifts and homotopies throughout. These may be chosen on each finite
jet by reductivity, compatibly by taking the images of the actual
solution spaces on the finite jets (or averaging a solution in
the completion). Take a to be the scalar f_3 modulo J. After
subtracting a times the identity, f_3 is a coboundary by E_3=k.
Subtract the homotopy with component P_2 -> P_3 to set f_3=0.
Then f_2 d_3=0, so E_2=0 similarly sets f_2=0 by a homotopy
P_1 -> P_2.

Now f_1 d_2=0. Its class in Ext^1_H(N,P_1) is an invariant map
Gamma_2^* -> E_1 and can only use the 55, since Gamma_2=55+462.
There is still a homotopy s:P_1 -> P_2 with s d_2=0 representing
the Sigma^* -> E_1 spinor class (identify Sigma with its dual).
Its contribution d_2 s hits that 55. Indeed the map on classes is
precomposition with d_2^* on right free generators. Its linear part
takes a 55 to its inclusion in the symmetric spinor pair times
one charge: d_2 is lambda multiplication from linear to quadratic,
with the opposite derivative on filled theta equal to the charge up
to a common sign. The charge multiplication Sigma tensor Sigma -> 55
is nonzero and this 55 occurs just once, in the symmetric square
([linear strand](../minimal_tower/README.md)). Thus the composite
is nonzero. The two spins of s agree in parity: the sector on a
P_2 generator pairs with the spinorial E_1 sector, with adjacent
terms suspended. Higher radical terms on this spinor class vanish.

Subtract a multiple of this homotopy, which leaves f_2 zero. The
remaining f_1 is a coboundary, killed by a homotopy P_0 -> P_1.
Then f_0 d_1=0 and f_0 descends to N -> P_0. This proves the
factorization modulo the scalar. Conversely every map through
an H-free module acts by zero on positive momentum Tor, whereas
the identity acts on Tor_3=k.

Such factorizations vanish on the charge head. Indeed the full
exterior volume kills N at the vertex by the complementary-word
argument of [PROJECTOR](PROJECTOR.md). On a free cover the kernel
of the volume at the vertex is exactly the radical. Thus a map
into a free module lands in its radical. It follows by Nakayama
and finite generation that a scalar plus any such factorization
is invertible exactly for nonzero scalar. In particular this step
does not require an idempotent or a globally nilpotent lift.

## Restriction of a factorization to the physical simple

Use [WAVE3](WAVE3.md). At j=0 the cubic socle, before incoming
gauge, is regular active Clifford times the all-active cubic Z+B.
The invariant multiplicity is one, from Z. There is no incoming
invariant: the quadratic coefficient is V_9+G4, disjoint from
F=44+84+128. Here use exactness of the socle sequence, not merely
inclusion of the quadratic socle into the preimage of that sequence.
Thus W0 exists and survives gauge. W and W0 are disjoint (j=3 and
j=0). On W the radical charges vanish.

Every free factorization returning to N lifts through the cubic
cover P_0 by projectivity. A strict map N -> P_0 is specified by
a T-linear coefficient row tau:N -> Gamma_3 via

    (top_PBW tensor 1)(h Phi(n)) = tau(h n)    for every h in H.

All signs are built into the free left module on its suspended
filled generators. The PBW pairing is perfect integrally, the
top coefficient is even, and replacing h by h a proves
Phi(a n)=a Phi(n) with no extra sign. The row itself need not
commute with charges.

Evaluate the row on the ordinary wave. Use the equivariant
underlying component inclusion of [RAY-QUOTIENT](RAY-QUOTIENT.md)
and the [normal comparison](../../p05_full32_pure_spinor_full_first_normal_transport-20261203.md).
Bosons are invisible since Gamma_3 is spinorial. Transverse
gamma-traceless spinor-vectors in the kernel of Clifford momentum
give the 128 with doubled boost +1 (the null vector has boost +2,
and its Clifford multiplication kills exactly the upper spinor
half). They solve the spinor equation, and the longitudinal
gradient does not identify them.

A regular row into a T-free target must vanish on the entire
marked vector-spinor at the vertex: apply the row to the spinor
gradient p tensor epsilon and read its linear term. Thus the
constant term on these representatives vanishes. At order l the
output has height 1+2l. Gamma_3 stops at 3, leaving just order
one, with image in its +3 transverse Z. This argument applies to
the whole wave, hence to every h n for n in W after localization.
The coinduced map on W therefore takes values in the free module
on those all-active generators. It is radical-annihilated, so has
no radical theta either. Its image in N is consequently contained
in W0 by the compact invariant multiplicity calculation.

## The off-diagonal arrow really exists

In the underlying T complex project to the ordinary gravitino and
take p wedge psi, projected to the gamma-traceless two-form spinor
1408 in Gamma_3. This is a regular coefficient row: cancel the
contractible pairs before cutting and invert the componentwise
isomorphism onto the minimal block as in [OPPOSITE](OPPOSITE.md).
This gives a regular equivariant chain projection, not a charge
projection. The curl kills the incoming spinor gradient, so it
descends to N. On the physical spinor-vectors it is nonzero and
already gamma-traceless, since both gamma trace and Clifford
momentum vanish. Equivalently the +3 transverse Z in the curl
has no gamma-trace target. The two-form spinor kernel has dimension
55 times 32 minus 11 times 32 = 1408 and highest weight 33111.

Coinduce this row by the displayed formula, and return to N by the
ordinary cubic cover. The map on W into the cover is nonzero by
evaluation at h=1. Its invariant copy survives incoming gauge by
the j=0 argument, so the composite e gives an isomorphism
W -> W0. Any other factorization on W is a constant multiple of
this one: the order-one row on the 128 is unique up to scale by
Schur and all other orders vanish. Together with the stable
endomorphism computation this proves both assertions.

## Consequence and limitation

For an actual free surjection pi:N -> C, changing source coordinates
can pass MIXED exactly if pi on W is a constant multiple of pi e
on W (including zero; when pi e vanishes, pi must kill W already).
Sufficiency uses pi composed with 1 minus that multiple of e.
Necessity follows from the automorphism formula. Proportionality
over the null field, when the second map is nonzero, gives a
constant by equivariance and transitivity, or by the ray boost.
The new surjection need not have the same retained kernel.

In particular in [profile 20](RAY19.md) pi(W0) is the indicated
simple: the all-active Z generator maps after radical volume onto
the top and generates that simple, and the graph of the compact
invariant is unique on the source at j=0. A wave image in this
same simple can be removed by the shear. An **independent** wave
image cannot be removed by any strict covariant source automorphism.
This does not prove that all maps have proportional images, or
that a profile-20 map exists. Nor does it classify changes of
target or arbitrary inequivalent surjections.

In fact, for fixed pi, adding any strict map N -> C through a
finite H-free module gives no further wave freedom. Lift the
second arrow through pi by projectivity (take equivariant lifts
on the free generators). The change is pi composed with a free
factorization N -> N, already covered above. The perturbed map is
automatically still onto. At maximum height below 19 even this
shear has zero image, by the final height observation in WAVE3.
