# Next reduction candidate outside the exhausted q,p^2 algebra

Status: representation preflight and proposed construction only. No new
primitive scalar fixture or constrained-superfield result has been computed.

## Why this is not another q-power scan

The published scalar-superfield inventory contains two Lorentz singlets at
level16 and one at level14. The symplectic Lefschetz power accounts for
one level16 singlet. The primitive middle-degree kernel therefore has one
additional scalar, independent of that power. The relevant inventory is
Gates-Hu-Mak, https://arxiv.org/pdf/2002.08502, section4.3.

A degree16 primitive invariant Omega would define a new fully
antisymmetrized scalar spinor-derivative symbol. Its p=0 symbol cannot be
represented by q^8, so it lies outside the polynomial family just excluded.
This is a reason to construct a genuinely new operator, not a reason to
increase q's order again. Neither its global kernel nor its suitability
as a supergravity reduction is known.

## Reuse the vector fixture to construct the invariant

The level16 vector11 highest fixture has just been independently verified.
Construct its complete vector intertwiner u:V->Exterior^16 S by the
negative-root sequence

    f1,f2,f3,f4,f5,f5,f4,f3,f2,f1.

The vector basis traversed is +1,+2,+3,+4,+5,0,-5,-4,-3,-2,-1. Read the
actual vector-channel Chevalley coefficients from the previously certified
gamma commutator projection. Normalize each descendant using those
coefficients, not an assumed unit coefficient for the short-root steps.
All normalization divisions must be checked exactly on device.

The candidate invariant is the equivariant contraction

    Omega_candidate = rho(G_0) u_0
       +2 sum_i [rho(G_(-i)) u_(+i)+rho(G_(+i)) u_(-i)].

The factor2 is the inverse null metric. Verify that the result is nonzero,
annihilated by all five positive simple roots, and primitive under Lambda.
If it vanishes, this construction has not supplied the missing scalar;
do not claim an invariant or start an operator-kernel calculation.

Because the level14 inventory has no vector11, the level16 vector belongs
to the primitive middle component. The gamma matrices preserve the
symplectic form, so their induced exterior action preserves this primitive
space. Nevertheless, explicitly checking Lambda Omega=0 provides an
independent implementation guard.

## Finite deliverable and next gate

Export the exact primitive scalar in the canonical zero-weight basis,
with all root, contraction, normalization and nonzero checks bound. The
published multiplicities would then certify uniqueness up to scale within
this primitive invariant line.

Only afterward construct its PBW-antisymmetrized Clifford operator and
specify the momentum-continuation test. An ordered product of D generators
is not automatically the antisymmetrized symbol when contraction terms
are present. Keep those lower-order momentum corrections explicit.

No surviving scalar constraint, off-shell multiplet, local splitting,
nonexistence theorem for all invariant operators, or irreducibility follows
from the existence of this invariant alone. Gauge subquotients remain a
separate surviving route and are not replaced by this candidate.
