# Exact scalar intersection of the remaining G,D kernel

Use [SCALAR-BRIDGE](SCALAR-BRIDGE.md) and put L = ker(G,D), D the
second 4224 anchor, not D3. The following is a calculation of
**L intersect Phi(H)**. It does not identify the rest of L.

To specify the radical convention in the bridge: for r in the
radical of the momentum form, c(r) is the same pure contraction as
the charge at r, up to the suspension sign. It anticommutes with
every c(s), so the kernel of D3 Phi is stable under these opposite
derivatives directly. Moving any radical letter to the acting end
of a PBW word kills a vector of the joint annihilator.

## A single quintic operator

G Phi = 0. On H the composite D Phi takes values in the Cartan
cubic 4224 times H. It is a homogeneous operator of weight five.
In the PBW decomposition the only possible coefficient is the
unique 33333 in exterior^5 S: see [weight log](phi_bounds.log).
The V times exterior-cube term has no such summand, and the
two-momentum term is too small in weight. Thus the operator is
an antisymmetrized fifth derivative, with no further lower PBW
terms. Its constant multiplier is nonzero by the upper bound below.

On a non-null ray divide out the common simple of all 32 charges.
The resulting map has type

    F -> Res(4224) tensor F,

where F is the 65536-dimensional exterior algebra of one D5
half-spinor. Its unique 660 cannot map anywhere. Indeed the
highest doubled weight is 80000 (traceless symmetric fourth power
on the ten-vector). At first weight 8 the top exterior line in F
is unique: fill all eight weights with positive first sign.
It is trivial on the residual Spin(8). A weight of F with first
coordinate 8-k differs by k distinct flips, with residual weights
drawn once each from all sixteen four-sign words.

Under the same Spin(8), taking first weight h leaves only k=8-h
flips. To supply the vector 80000 in the **tensor product** one
needs h at least 5 by the bound 3 on the Cartan factor.
The Cartan factor restricts by interlacing to the four D5 types
(3,3,3,3,j), j = -3,-1,1,3. To compute the multiplicity at 80000,
multiply their Weyl numerators by the weights of F.
The [exact character calculation](gd_scalar.rs) gives
[zero](gd_scalar.log) there. It reconstructs F by exterior
multiplication and compares to [one_flip](one_flip.log).

Here is also an elementary check without Weyl summation.
Restrict to Spin(8) and the first torus. The Cartan factor is the sum of the
four D5 types above. Branch **each D5 type to B4** fixing one
vector of the first two-plane, then to D4 fixing both. The
interlacing chain is

    (3,3,3,3,j) -> (3,3,3,b) -> (3,3,c,d),

with 3 >= b >= |j|, 3 >= c >= b and |d| <= b. So every possible
Spin(8) partner has first two coordinates 3 and third at least
1. F therefore needs k=3 flips; the Cartan factor must then be
at its first-coordinate maximum 3. At that extreme its Spin(8)
types are exactly (3,3,3,j), by deletion of the first coordinate
in the highest weights. Three distinct flips cannot reach three
initial threes: there are only two sign words starting with three
plus signs. This proves absence. The argument is unchanged for
the dual. The neighbouring type 71111 has positive target
multiplicity, so the same absence would not follow for it.

Conversely by [CARTAN-PAIRS](CARTAN-PAIRS.md) and its [joint
bounds](check_extra.log), imposing D as well as G and 45056
leaves at most a single 80000 on the multiplicity side. By the
bridge the G and 45056 kernel is exactly Phi(H). Consequently

    ker(D Phi) over the generic field = charge simple tensor 660,
    rank_T (L intersect Phi H) = 65536 * 660 = 43253760.

This also proves D Phi is not identically zero. Over T the
intersection is Phi of the saturated generic 660 submodule of H,
since the target is torsion-free. It is not a quotient with generic
type 660. At a nonzero null point the entire radical annihilator
in H is killed by the fifth derivative: five active letters have
absolute doubled boost five, beyond three on the output, and all
other words have a radical letter. This fact does not identify the
specialization of the saturated kernel with the specialized kernel.

By injectivity of D3 Phi on the puncture, **no nonzero physical
wave can be obtained from the scalar intersection alone**. It
does not follow that L has no other directions. In particular,
the 660 result cannot by itself settle freeness for G,D, nor
can it be substituted for any of the selected 117 certificates.
