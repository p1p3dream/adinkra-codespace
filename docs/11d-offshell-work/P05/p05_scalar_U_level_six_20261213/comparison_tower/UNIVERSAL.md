# The comparison that survives for constrained parameters

Use the notation, first symbols and comparison premise of [the two
towers](README.md). **Drop** the finite H-projective-dimension condition.
Retain a finite T module M with an actual strict H action on the
quotient. Write N for the ambient reference quotient. Assume the gauge
spinor to two-form charge on Tor₁ is nonzero. This is a constraint on
the original module, not something to infer just from its field count.

There exists an even equivariant H map

    f : M -> N

which is an isomorphism on all positive momentum Tor and on the marked
583-dimensional **symbol images** in the origin fibres. An isomorphism
on symbol images need not be an isomorphism on physical cohomology.
Surjectivity of f is NOT asserted.

## Construct the comparison in the direction with bounded target

Let P be an equivariant free H resolution of M, possibly infinite, and
C the four-term reference resolution. Set f_i=0 for i>3. Choose
f₃:P₃ -> C₃=H representing the generator of Ext³_H(M,H)=k using
section 1 of the classification and the top PBW pairing. This is a
cocycle, including against P₄. To construct f_(i-1) the obstruction
is the class of d_C f_i in Ext^i_H(M,C_(i-1)), since the equation is

    f_(i-1) d_P = d_C f_i.

It is a cocycle by the preceding identity. In order the invariant
obstruction spaces are

    (k ⊗ Σ)^Spin,    (0 ⊗ Γ₂)^Spin,    (R_M ⊗ Γ₃)^Spin.

All three vanish by the spin types of R and Γ₃. At each step take an
equivariant lift, with the usual parity signs. Thus f exists strictly
as a map of modules.

Apply the PBW functional to f₃. A generator of Ext³_T(M,T) has nonzero
constant on the last generator of a minimal T resolution: this follows
from the minimal presentation in degree three. On the target C₃/mC₃
its Tor₃ is the common kernel of the 32 exterior generators, the single
top word, on which that functional is one. Consequently Tor₃(f) is a
unit, normalizable to one. Naturality of the first symbols b₃ and b₂
then gives isomorphisms on Tor₂ and on the 55 inside Tor₁, since the
coefficient images span V and Λ²V respectively.

The nonzero gauge-spinor charge into that 55 forces a nonzero map on
the unique 32 by commutation. The reduction of Ext¹ to the dual of
Tor₁ has image V + Σ by section 1. Hence the induced right H map
R_N -> R_M is nonzero on the spinor and must be an isomorphism;
naturality also gives the V isomorphism. Finally the coefficient images
of b₁ span all 66+165+352 marked directions. The chain identity gives
the claimed blockwise isomorphisms. Without the gauge-spinor hypothesis
only the comparison through the 55 and the 165 is automatic by this proof.

## A concrete restriction on smaller candidates

Choose a finite free H module F whose images supplement f at the top
of N. By Nakayama there is an exact sequence

    0 -> K -> M ⊕ F -> N -> 0.

The positive Tor isomorphisms imply K is **T-free**, with K/mK injected
into (M ⊕ F)/m. Moreover the sequence splits over T. Indeed the edge
value of its class in Ext¹_T(N,K) is zero by fibre injectivity. By
section 1 the only possible classes remaining are alternating linear
rows on the metric V with coefficients in K. Lift the minimal T
presentation of N to M ⊕ F, stacking these rows onto its first
differential. This presents the middle term: lift the generators, add
K generators, and use exactness to express every relation. On V, the
symbol of the middle term is a symmetric gradient since Tor₁ maps
isomorphically and the original M has the ordinary symbol. Antisymmetrizing
the momentum index and parameter index therefore gives zero, independently
of the choice of section (a change adds only symmetric rows on V).
It reads twice each alternating coefficient in K. Thus the class vanishes.

This is a restriction on **all** smaller constrained candidates in this
category: each would give a T-split H-extension of N by a T-free K
which is not H-split. Indeed a splitting over H would inject N into
M ⊕ F with projection back to N the identity. The portion factoring
through F vanishes on the J-top of N: otherwise a map N -> F would
hit a unit coordinate, splitting off a free summand of N, impossible
because the exterior top word kills N/mN. It follows that f is onto,
impossible at smaller generic rank. This is a relative extension problem,
not permission to take a generic projector. An H-free K is also impossible:
apply the top PBW functional to each coordinate of its extension class.
Coinduction identifies these with T extension classes, already zero.

In particular the next issue for a smaller candidate is a genuinely
nonprojective charge action on a momentum-free kernel, not another
finite tower of unconstrained fields. This argument does not exclude
such kernels and does not assign a kinetic operator.
