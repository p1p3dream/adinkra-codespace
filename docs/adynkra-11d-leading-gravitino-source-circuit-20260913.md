# Leading gravitino source: explicit two-path finite circuit

Status: analytic specialization of the certified finite comparison circuit,
using the now coefficient-verified HF tensor. The full lambda^3 theta^4
polynomial has not been expanded or compared to the published expression.

## Notation and fixed arrows

Work at p=0. Let b=theta partial_lambda and write v,w,z for the polarized
rank-1, rank-2 and rank-5 bilinears lambda C Gamma theta. Each is odd.
All products below are ordered matrix products with odd coefficients,
not commuting tensor contractions.

Use d1,d2,d3 from the leading graviton and three-form notes. The field-to-
boson arrow from a gravitino is -BF(lambda); the field-to-spinor-ghost
arrow is L(lambda)=-HF_raw(lambda)/108. The next spinor-ghost arrow is
Qg(lambda), with vector rows theta C Gamma_r and two-form rows
-theta C Gamma_(ab) when evaluated at theta.

The new exact tensor result defines L(v,w,z) simply by replacing its
symmetric lambda bilinears with v,w,z, in the six-channel contract:

    L = (27 T0 - 4 T1 - 4 T2 - 3 T3 - T4)/32.

The physical HF quadratic polynomial uses the symmetric-pair weights in
its original convention. Consequently b L(lambda)=2 L(v,w,z), just as
b d_i(lambda)=2 d_i(v,w) for the three quadratic bosonic arrows.
For linear arrows b BF(lambda)=BF(theta), and similarly for Qg.

## Euler denominators and signs

The inclusion is I=sum_j(-h D0)^j with h=b/(lambda degree+theta degree).
Since b I_j=0, differentiation of the existing coefficient does not add
another term at the next step. Moving the odd D0 across theta degree j-1
contributes (-1)^(j-1), in addition to the minus in -hD0. For four steps
the product of these signs is (-1)^(1+2+3+4)=+1.

Exactly two paths reach F0 from the gravitino F4:

1. Linear BF, then three quadratic bosonic arrows. Their Euler
   denominators are 1,3,5,7. Polarization contributes 2^3, giving 8/105.
   The arrow itself is -BF, so its contribution has a minus sign.
2. Quadratic L, linear Qg, then the quadratic d2,d1. The denominators
   are 2,3,5,7. Polarization contributes 2^3, giving 4/105.

There are no other p=0 paths in the bound F-index grading. Thus

    Phi_psi = -(8/105) d1(v) d2(v,w) d3(v,w) BF(theta) psi
              +(4/105) d1(v) d2(v,w) Qg(theta) L(v,w,z) psi.

This is an explicit finite polynomial circuit of degree lambda^3 theta^4.
It includes the spinor-gauge intermediate, even though its final input is
a physical gravitino. Dropping that path changes the chosen comparison.

## Smaller equivalent circuit

For a bosonic field input, the prior result gives

    Phi_B = (1/6) d1(v) d2(v,w) d3(v,w).

For a spinor gauge input, the three-step denominators are 1,3,5. Hence

    Phi_epsilon = (4/15) d1(v) d2(v,w) Qg(theta).

The leading gravitino circuit can therefore be written

    Phi_psi = -(16/35) Phi_B BF(theta) psi
              +(1/7) Phi_epsilon L(v,w,z) psi.

The ordering is part of the formula. In the last term the odd coefficient
of L lies to the right of the three odd factors in Phi_epsilon.
Substituting an odd input into a commuting formula would lose this sign.

## What this does and does not establish

This specializes an already defined finite chain-map construction; it is
not a search for a favorable momentum evaluation. All matrix arrows and
normalizations are fixed by prior coefficient checks, including the newly
identified six-channel HF. It gives a reproducible compact representative
without first expanding tens of billions of possible polynomial slots.
The finite-circuit proof, rather than a new brute-force coefficient scan,
is the justification for the formula.

An independent mixed-degree denominator benchmark and explicit selected
coefficient replay are still useful validation tasks. Simplification to the
published two tensor shapes may require Fierz identities, the pure-spinor
ideal, or a source gauge homotopy. Literal equality of gauge representatives
must not be assumed. The printed field phases and rightmost-charge
conventions are still open comparison gates. Higher-momentum/theta terms,
source interaction normalization, and scalar-U irreducibility are not
claimed here.
