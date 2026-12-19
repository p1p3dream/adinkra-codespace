# Unrestricted derivative three-gravitino Noether coefficient theorem

## Statement

For the action, transformations and conventions in the bound contract,
the complete zero-boson one-derivative three-gravitino Noether identity
holds with

    S4 = (W+X)/2.

The quadratic-fermion transformation uses the tested hatted connection
and flux, together with the compensating spinor Lorentz transformation
required by symmetric-vielbein gauge. The identity does not impose the
free field equations, transversality, gamma trace or physical-state gauge.
It is unique within the declared three-contact ansatz for that fixed
transformation. Neither ansatz completeness nor irreducibility is asserted.

## Coefficient coverage

At derivative momentum e0, all 32 parameter spinors, 352 differentiated
vector-spinor components and 61776 canonical pairs of constant gravitini
are evaluated. This gives 695,844,864 integer coefficient rows. The operator
is homogeneous and linear in the single derivative momentum. Global
Lorentz covariance transports the complete e0 identity to the timelike
open set; polynomial continuation then gives all derivative momenta.
This argument does not identify timelike and spacelike Lorentz orbits.

Antisymmetrization includes all three pairings of the parameter with the
three gravitini, including the first pairing that vanished on the earlier
gauge slice. The full metric vertex includes the inverse-vielbein and
volume variation of the RS kinetic tensor. The three-form vertex and
Lorentz-compensator contraction are included separately. The hatted
connection and flux contributions multiply the unrestricted free Euler
operator rather than dropping it on a physical-state slice.

The resulting exact affine system is

    [QT,18 QW,36 QX] (x,y,z)^T = 9 B16+36 Ccomp+12 LhatE.

Three independent modular pivots show rational column rank at least three;
three columns bound the rank from above. The GPU reconstructs (0,1,1)/2
and verifies the integer identity on every row, with no residual. This
proves consistency over Q independently of the modular proposal and
uniqueness in the three-dimensional contact span.

## Arithmetic and execution evidence

Every one of the 4,179,034,112 raw tensor-core products is independently
recomputed with integer DP4A contractions. All agree. Input factors are
guarded int8 values; each inner dimension is at most 1216, so even the
conservative product bound 1216*127^2 fits int32. Assembled coefficients
are separately guarded before int16 packing. Actual maxima are 864 for
contact columns and 180 for the right-hand side. Rational verification
uses bounded int64 products, not floating-point residual tolerances.

The right-hand side has 8,273,280 nonzero rows; the three contact columns
have 12,670,080, 5,529,984 and 8,596,416 nonzero rows respectively. Nonzero
controls prevent an all-zero factor construction from passing vacuously.

Memcheck, synccheck, device and replay have identical results and payloads.
Payload SHA-256:

    bcdae3798a964a4abef951924a5d48ed9abc1537283e7717e84d91da5a155b0a

Recorded stage wall times: 146.8941, 5.2306, 3.1374 and 3.1458 seconds.
These are runner stage timings, including stage IO/checking, not a claim
that compilation or transfer used no CPU.

The written derivation and artifact binding are not an automated formal
proof checker. Independent arithmetic replay uses the same input factors;
it does not replace the separate formula/action convention review.

## Remaining claims

This is the zero-boson derivative three-gravitino sector. Covariantization
of a complete nonlinear action, flux times three-gravitino terms, five-
fermion terms and nonlinear supersymmetry algebra closure require their
own arguments. No full off-shell auxiliary formulation, scalar-U reduction,
or irreducibility theorem is supplied by this result.
