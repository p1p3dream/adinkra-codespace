# Three invariant section defects and a cost for changing the null lattice

In the setting of [CARTAN-DEPTH](CARTAN-DEPTH.md), the saturated M has
**exactly three** Spin(11)-invariant classes in H¹(X*,M), two at
dilation weight 10 and one at 12. Equivalently these are the invariant
part of the vertex section deficit of Ctf. These are neither physical
states nor a count of all (non-invariant) classes.

## Two remaining weights

Use [the associated table](high.log). Only weights 10,12,14 contribute
in degree one. Weight 10 is already settled. At weight 12 the qS
vector in degree two maps isomorphically to the scalar in degree three:
the invariant cochain x -> sum e_i tensor (e_i wedge x) on Λ²V,
under the [actual parameter shear](HIGHER.md), has derivative three
times the identity on Λ³V. Hence qS has zero invariant cohomology
here. On S/qS two degree-one sources (16,36 at count five) face one
degree-two target (16 at count four). The 16 arrow alone hits the
target: the [gamma wedge](SPIN-WEDGE.md) is injective also at
exterior degree one, since 9−2 = 7 > 0, and both invariant spaces
on that arrow have dimension one. This leaves exactly one class.

At weight 14 the only degree-one source is the count-six vector in
S/qS, and qS contributes nothing. Its connecting map has a nonzero
component in the count-five 36. Indeed the [archived field shear](../../p05_full32_cartan_enlarged_null_field_rotations-20261203.md)
and [normalization](../../p05_full32_cartan_simultaneous_relative_lorentz-20261203.md)
send a vector b to the two-form a wedge b plus a scalar term under
rotation a. Restoration contributes spinor descendants, not a 36.
To see this on all W, the corrected operator commutes with the active
algebra and the restored term uses one radical. Stripping off the
active simple, a radical on the vector input has spinorial type,
so the restored term cannot contribute to the two-form multiplicity.
On the invariant cochain v -> sum e_i tensor STF(e_i tensor v),
evaluate the derivative on e_a,e_b for a distinct from b. The
e_a wedge e_b component is STF(e_a tensor e_a + e_b tensor e_b),
whose aa entry is 7/9. This detects the nonzero arrow even after
discarding count four, so no class from count six survives. See
[signed checks](low.rs) and [log](low.log).

## A necessary condition outside the intermediate interval

Suppose on X* there is an exact equivariant sequence

    0 -> M -> P -> F -> 0

with P extending with ordinary depth eight, and F a coherent change
supported on the null cone, with its strict charge action. This time
P need not embed into N. The connecting map on invariant sections of
F must surject onto the three classes. Filter F by powers of q,
then each homogeneous layer on Z by radical count when available,
or simply take its compact fibre. Any invariant section of a bundle
on Z is determined by a compact invariant vector at the basepoint.
Left exactness on sections therefore bounds the number of invariant
sections by the sum of compact singlet multiplicities of the layers.

Each q-layer fibre is a module for the active Mat(256); after
factoring W its compact multiplicity R is arbitrary. A singlet
in W tensor R costs one copy of 44, 84 or 128 in R. Thus **at least
three** such copies are required, counted across all layers. Even
with repetitions the total length at (q) must be at least
3·44·256 = **33792**. This excludes a repair on this side made
only of copies of the ordinary 256 with trivial multiplicity, however
many, and excludes total length at most the old 22528. This is a
necessary cost on the added quotient F, not a sufficient criterion
or a rank in generic momentum. A free supplement instead of a
torsion quotient meets the separate [higher obstruction](HIGHER.md).

This does not test changing the generic image, a sublattice in the
opposite direction, or a new system with independent equations.
Run sh verify-null-repair.sh from this directory.
