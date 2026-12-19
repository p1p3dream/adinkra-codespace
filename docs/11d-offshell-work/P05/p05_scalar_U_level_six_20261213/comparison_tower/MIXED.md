# One remaining mixed reduction is a quotient problem with a divisor test

[CROSS-CUT](CROSS-CUT.md) uses two restrictions. It does not apply
to a restriction of fields and a **quotient** on the opposite side.
Here is a criterion for this latter operation, not a claim of existence.

Use [the same two strict parents](OPPOSITE.md) over T and their actual
cross pairing, written as an injective map

    e : R(-p) -> Hom_T(N(p),T),   e(r)(n)=r(D_3(p)n).

In this notation R(-p) means pull back the T-module along the momentum
involution first. Use the stated signed dual charge on the target.
Injectivity follows from generic perfection and torsion-freeness
of R(-p): it is locally free off the origin by the component
comparison and unit cancellations, and has depth at least eight
at zero by its length-three minimal momentum resolution. In
particular it has no vertex torsion.

## A necessary and sufficient test

Let C be a finite **T-free** strict charge module. Fix an even strict
surjection q:N(p) -> C(p) (q here is a map, not momentum squared).
Covariance can be imposed throughout. There is a unique regular
strict lift

    k : C(p)^* -> R(-p),             e k = q^*

if and only if q kills the actual field kernel of the pairing over
the residue field at the generic prime (p²). This is a test on
all wave directions over that field, not a dimension comparison or
an assertion based on sampling one momentum.

Indeed over the fraction field the lift must be e^(-1) q^*.
At a height-one prime outside p² the map e is an isomorphism by
the [ordinary complex](../../p05_117_transverse_restriction_20261212/regular/locality/README.md)
with its unit summands. At (p²) the two lattices are free and e is
equivalent to a diagonal of units and **simple** p² entries. To see
the last assertion, split the incoming gauges and outgoing identity
maps on the puncture; cutting cancelled unit pairs can retain a
unit across the middle. The remaining normal map is the one of
the [transported ordinary comparison](../../p05_full32_pure_spinor_full_first_normal_transport-20261203.md).
The nonzero quadric is a single geometric Spin orbit; the normal
on the 256 kernel and cokernel directions is invertible there, hence
at the generic prime. Equivalently a factor of exponent greater
than one would have zero first normal in that direction.
The quadric remains prime upon completion by irreducibility of its
quadratic initial form. Overall unit choices, including ordinary +2
versus raw -4, do not change this divisibility test.

In such diagonal bases the inverse divides precisely the wave
coordinates by p². Every row of q is divisible in those coordinates
exactly when it vanishes there modulo p². This proves the height-one
criterion. There is no extra denominator at the vertex:
R(-p) is reflexive by the local freeness and depth just proved
(torsion-free, S2 over a regular ring). It is the intersection of
its height-one localizations inside its generic fibre. Apply this
to each dual generator. Charge commutation with the signed dual
and any covariance follow from the generic identity by uniqueness;
no equivariant splitting is taken.

## What this gives, and what it does not give

Given the lift, put M=ker q and P=R(-p)/k(C^*). There is a strict
pairing P x M -> T by the original formula since k(C^*) annihilates
M. To see exactly what was lost, choose a T-section s of q. It exists
because C is T-free. Evaluation on s(C) retracts k:
r maps to the functional c -> e(r)(s(c)). In these T-splittings
the old pairing is block diagonal, with the evaluation unit on
C^* x C and the reduced pairing on P x M. The off-diagonal blocks
vanish by the kernel definitions. The splittings are not asserted
to commute with charges.

Thus all fibre radicals and nonunit normal data are preserved by
this operation, including the 583 and 256 in their separate fibres.
The positive momentum Tor and first symbols are unchanged up to
removing free slots, since the decompositions split over T. A
nonzero C would give a smaller strict **pair**, not a self-dual
multiplet. Conversely a mixed deletion of this specified form must
pass the generic wave-killing test. There is no criterion here for
a nonfree C. The matched 329273 defect is unrelated.

This narrows the search: a nonzero C cannot be H-projective, or
q splits by projectivity and contradicts indecomposability of N
(N itself is not T-free). Also C0 is a quotient of A=N0/W_N by
the identity e k=q^*, so its top is a quotient of Γ₃. If covariance
is imposed this leaves 1408, 4224 or both as the generator types.
This does not make the choice of top a presentation. In particular
the [saturated Cartan quotient](SATURATION.md) cannot supply C.
The other trivial candidate C=0 deletes nothing.

[Controls](mixed.rs) verify integral mixed cancellation on simple
normal blocks, and show exactly why the same criterion would fail
for a doubled divisor. For a one-generator exterior algebra the
radical embeds in the regular module and pairs perfectly with the
opposite quotient, though no charge-linear section exists. These
[checks](mixed.log) test the algebraic steps, not a new 11D probe.
