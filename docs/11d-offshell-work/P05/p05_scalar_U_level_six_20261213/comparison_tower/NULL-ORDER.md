# Exact transverse splitting order for the ambient 117 isotype

This concerns the [canonical pure-spinor field quotient N](../../p05_117_transverse_restriction_20261212/regular/strict_parent/README.md)
under its finite comparison premise. This is not the [raw scalar
extension](../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/POLE.md).
The local projector conclusion for N was already known; [the Tor
proof](PROJECTOR.md) gives another argument and applies its positive-Tor
test to a wider class.

Write q=p², O the localization at the generic prime (q), K its fraction
field and H the Clifford charge order over O. In this note N is localized
to O. Take **all** multiplicity types (3,3,1,1,±1) in the generic
charge and little-group representation. They form a rational isotype U
by [the corrected rotation construction](../../p05_117_transverse_restriction_20261212/regular/strict_parent/AUDIT.md).
Put L=N ∩ U. For the even H-module extension

    0 → L → N → N/L → 0

the annihilator of its class over O is **(q⁸)**. Equivalently q⁸ times
identity on L extends to an even H-map N → L and no smaller power does.
The equivalence follows by applying Hom_H(−,L) to the sequence.
No rotation intertwining is required of the retraction. The splitting
order is not the order of the kinetic equation or a count of waves.
It is eight also on a transverse parameter with q=−4δ up to a unit;
ordinary component normalization +2 is a different convention.

## Lower bound: a trace on the multiplicity, not on the full fields

After passing to a splitting extension choose the simple charge space S
and a chirality operator χ on S, normalized to square to 1. The central
spin rotation z=−1 fixes momentum and reverses all charge labels.
Choose the implementer χ given by this rotation on the Fock simple
(even vacuum). Thus on a generic module S tensor W the action of z is
χ tensor Z. Equivalently Z acts on the multiplicity by stripping off
the left implementer. For an even H-map a=1 tensor A write

    τ(a) = tr_W(Z A).

This is additive in an exact sequence with compatible maps and z
actions: taking simple multiplicity is exact, and then use ordinary
trace additivity. The implementer is chosen consistently on every term.

Suppose r:N → L extends f times the identity. Compose with inclusion
to obtain a. The generic image lies in U and the diagonal map there
is f. On its multiplicity both types are spinorial, hence Z=−1.
The [two censuses](../../p05_117_transverse_restriction_20261212/regular/strict_parent/census.log)
[agree](../../p05_117_transverse_restriction_20261212/regular/strict_parent/check.log)
on 43 copies of each 560. Therefore

    τ(a) = −43 · 1120 f = −48160 f.

No choice of the off-diagonal block affects this. The central rotation
acts on the field term as a fixed sign times theta parity. One may
take the even part of any ungraded lift since L is stable under z.

**PBW divisibility lemma.** On a free term A^j=H tensor Γ_j of the
signed incoming resolution use the top theta generator in each slot.
It is fixed by theta parity. On Γ_j the central sign is (−1)^j, and
on H the central rotation acts by conjugation by χ generically.
The suspension sign on charges changes neither fact. Since
H_K=End(S)=S tensor S*, each diagonal right multiplication by y has
multiplicity trace with twist (−1)^j tr_S(χ y); transpose does not
change this formula. Off-diagonal entries do not enter.

Diagonalize the translation pairing at the DVR, adjoining square roots
of units as necessary. It has 16 unit directions and 16 directions of
valuation one: slash p has rank 16 modulo q by a null partner and
determinant a unit times q^16. Put t²=q and divide the latter generators
by t to get normalized unit generators. On any normalized blade of
length l less than 32, tr(χ blade)=0. Indeed conjugating by an included
generator gives sign (−1)^l after the twist, and by an omitted generator
sign (−1)^(l+1); for l=0 use an omitted generator. Only the full volume
can survive. An **integral** top PBW blade brings exactly sixteen t
factors, so its trace is a multiple of t^16=q^8. Basis changes of unit
determinant up to a unit preserve divisibility. This proves the lemma.

Lift a to an even chain map on the finite H-free resolution, by
projectivity and parity projection. It need not respect rotations or be
idempotent. Its alternating multiplicity trace computes τ(a), so q⁸
divides 48160 f, and hence f in characteristic zero.

## Upper bound: a noncanonical local splitting after scaling

N is O-free by the [punctured comparison](../../p05_117_transverse_restriction_20261212/regular/strict_parent/AUDIT.md).
It is H-projective: its finite H-free resolution splits successively
from the left, since the O-free syzygy quotients have positive Ext into
H zero by [coinduction](../gauge_rigidity/LIFT.md). A projective
summand of a finite free module suffices; no choice of a covariant
free basis is used.

Over the faithfully flat splitting DVR O' also containing t, let H'
denote the extended order and R the normalized Clifford order. Then

    q⁸ R ⊆ H' ⊆ R = Mat_65536(O').

Indeed normalized PBW words have at most sixteen denominators t; the
unimodular split Clifford algebra is a full matrix algebra by the
hyperbolic exterior model. Embed N' as a summand of (H')^b. In R^b
intersect the extended generic U with that lattice. The intersection
is R-stable, since U is stable over the generic charge algebra. It is
saturated over O', so by matrix units it splits over R: the corresponding
multiplicity quotient is torsion-free and hence free over the DVR.
Restrict a retraction to N' and multiply by q⁸. The result lands in
(H')^b ∩ U = L', since N' is a summand and N'/L' is torsion-free.
It acts by q⁸ on L'. Take its even part if necessary.

The chosen retraction is **not** asserted canonical or Galois invariant.
The obstruction to extending q⁸ id is an element in the cokernel of
restriction Hom_H(N,L) → End_H(L). These finite presentations commute
with flat base change, and faithful flatness detects its vanishing.
This descends existence, not a preferred choice. It does not prove that
the canonical rotation projector has the same pole, nor does it glue
these homomorphisms across the origin.

[Control](null_order.rs) reads the signed inventory, checks the PBW
counts by bidegree, and compares ordinary and twisted traces on a
literal four-generator model ([log](null_order.log)). The 43 pairs
are not individual physical multiplets. The 256 nonzero-null states,
583 ordinary vertex comparison and 329273 matched defect are unchanged.
