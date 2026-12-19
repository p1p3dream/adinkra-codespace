# Published quartic action coefficient match

## Claim and convention

The declared quartic action S4=(W+X)/2 matches the quartic part of the
published component action in Appendix C of Bossard, Kleinschmidt and
Sezgin, arXiv:1907.02080v3, under the explicitly stated algebraic bilinear
convention map and overall action normalization -1/2.
https://arxiv.org/pdf/1907.02080v3

This is a recovery of known component dynamics. It is not a new extension
of Einstein dynamics, a new proof of every nonlinear Noether sector, or a
construction of the missing scalar-superfield reduction.

## Connection part

The preceding full coefficient join proves that the published hatted and
stationary connection corrections are precisely G4/4 and K=C72/72 in our
convention. In particular their gamma5 difference was checked explicitly,
not absorbed into a fitted coefficient. The action uses their average in
the RS derivative but uses the stationary connection in the Einstein term.

Let J=J4/4 be the RS spin current and H the verified Palatini quadratic
form. The complete stationary equation is HK+J=0. Therefore the Einstein
torsion term plus the stationary half of the RS insertion cancels:

    (1/2) K^T H K + (1/2) J^T K
      = (1/2) K^T(HK+J) = 0.

The remaining hatted half is (1/2) J^T(G4/4)=W/2. This is why the separately
computed torsion quartic T is not an extra term in this averaged-connection
expression. Adding it again would double-count a cancelled contribution.
The cancellation uses polynomial equality and the full stationary equation,
not only the physical equations of the graviton or gravitino.

## Pauli part

The new Pauli producer checks every entry of the source's antisymmetrized
gamma product against Mhat(F), for each increasing unit four-form. All
40,888,320 coefficient comparisons vanish, with 570240 nonzero controls.
There is no gamma-trace or physical-state restriction. Repeated vector
indices retain the gamma-product contraction terms.

After the bilinear sign map and overall action factor, the source Pauli
coefficient is 1/384. Contracting a unit four-form over all ordered indices
contributes 4!=24, so the term is

    (1/16) psi^T Mhat(F+Fhat) psi.

Its ordinary-flux part is the previously fixed (1/8) psi^T Mhat(F) psi.
Using Fhat-F=G2/2, its quartic part is

    (1/32) sum_F (psi^T Mhat(F) psi) G2_F = X/2.

The complete quartic contribution is consequently (W+X)/2, exactly the
coefficient combination selected by the independent unrestricted derivative
three-gravitino Noether test. Local-frame covariance extends the algebraic
bilinear comparisons to arbitrary invertible vielbeins with the shared
metric/contraction conventions.

## Computational receipt and boundary

All four Pauli-join validation modes agree. Payload SHA-256:

    965e57dcec78edbc2dd55c6205c9d0e1ea42912cd4bae7dc65a663681aad2df2

Normal execution was 0.2397 seconds. The prior connection/flux comparison
and the independent 695,844,864-row derivative Noether theorem are separately
bound. This note assembles their action-coefficient implications.

Matching the published action is not a fresh GPU verification of its
flux-dependent three-fermion, five-fermion or nonlinear algebra identities.
Those scopes remain explicitly unverified by this calculation. Equally,
a component action match does not identify the normalized pure-spinor
superfield source, its non-minimal interaction measure, or Gates's scalar U.
