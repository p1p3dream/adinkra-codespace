# A scalar cannot meet these three conditions together

Take one unconstrained 11D scalar U, working linearly in characteristic
zero after complexification. Consider a homogeneous Lorentz-equivariant
strict gauge reduction 0 -> C -> U -> F -> 0 with nonzero torsion-free F
and with the geometric supercharges preserving C. Exclude C=0, which
leaves the regular representation. The following cannot all hold:

1. C is a free module of component gauge directions at the momentum
   origin. Its actual inclusion is allowed to lose rank there.
2. F is generically irreducible for the **combined** action of the
   32 supercharges and the connected massive little group.
3. At nonzero null momentum, the field fibre contains the ordinary
   256 as an invariant subspace, including trivial action of null
   rotations and of the radical supercharges.

This requires **no** kinetic pairing or statement about Tor of the
ordinary metric formulation. Conditions 1 and 3 are substantial. A
reducible gauge tower need not have free C. A wave in further cohomology
need not embed as a subspace. This theorem does not decide the general
11D problem.

## Proof and counts

Use right multiplicity dimensions for the kernel, not field counts.
At generic momentum the scalar is the regular matrix algebra. A
left submodule is given by a row subspace; for combined simplicity
the remaining right representation must be irreducible. The total
right dimension is 65536. The independent character and layer tests
for a free C are:

* [Initial character bound](README.md): 165886 possible nontrivial
  inventory vectors down to 657, counting multiplicities and pairing
  conjugate types, not counting choices of lines.
* [Width](KERNEL.md), [active](ACTIVE.md), [parity](PARITY.md),
  [first layer](LAYER.md), [slice](SLICE.md) and [moving axes](AXES.md):
  141, 118, 106, 55, 38, 8 respectively.
* [Projective obstruction](SINGLET.md): seven remain. A quotient
  with only one singlet would have projective dimension at least seven.
* [Null rotation](SHEAR660.md): the two cases with kernel dimensions
  64876 and 64875 have field multiplicity 660 and 660+1 respectively.
  Neither can meet condition 3.

For the five other [rows](axes_count.log), the remaining field
multiplicity contains 660, both conjugate 2640s, one 4312 and one 770, with
possibly one 120 and zero, one or two singlets. The 660 is a proper
characteristic summand, separated from the others even without a
choice of multiplicity basis. Thus condition 2 fails. This argument
does not supply a regular supersymmetric splitting on the null cone.
It also does not determine whether these five kernel inventories
are realizable. A different proof for [regular Ward actions](../mixed/WARD.md)
uses a different contract.

The field counts here are not the ordinary 583 at the origin, the
329273 matched-image defect in a separate construction, or a new
count of nonzero-null waves.

## Short proof for just the three-way incompatibility

No numerical layer elimination is needed for this version. The generic
right representation of the free kernel has an outer-invariant character:
its character times the massive simple extends to Spin(11), and the
simple is itself outer invariant and cancellable in the character ring.
The same holds for its complement. Thus a single irreducible complex
type must be self-conjugate. [Direct lookup](direct_free.rs) in the two
independently checked one-sided lists (using [this serialization](one_side.log))
leaves [only 1, 770 and 660](direct_free.log) out of seven such types.
The singlet has no transverse wave multiplicity at all: after removing
the active factor only 44+84+128 remains. The 770 complement leaves
the width-eight type in the kernel, so [ACTIVE](ACTIVE.md) and
[PARITY](PARITY.md) exclude it including a moving line. The 660 fails
by [the shear](SHEAR660.md). Thus the longer counts refine the question
about free kernels even when generic irreducibility is dropped; they
are not hidden dependencies of this last short argument.
