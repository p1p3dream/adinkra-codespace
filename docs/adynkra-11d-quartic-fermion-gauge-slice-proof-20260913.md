# Exact quartic-fermion gauge-slice coefficient result

## Statement

In the three-contact ansatz and conventions of the bound contract, the
necessary gauge-slice Noether identity has the unique rational solution

    (x,y,z) = (0,1/2,1/2),   S4 = (W+X)/2.

This is a necessary restricted identity, not full quartic invariance or
an assertion that the three-contact ansatz exhausts all local quartics.

## Witness and argument

The producer assembles all 32 parameter spinors, all 32 differentiated
vector-0 gravitino spinors at p=e0, and all 61776 antisymmetric pairs of
constant gravitino components. This gives 63,258,624 coefficient rows.
The free Rarita-Schwinger Euler operator annihilates this differentiated
pure-gauge mode. It also annihilates the constant modes. Therefore any
quadratic-fermion transformation contribution multiplying that free Euler
operator vanishes here, without choosing that transformation.

The contact and bosonic-source factors give the contract's matrix equation

    [QT,18 QW,36 QX] (x,y,z)^T = 9 B16.

The GPU modular elimination finds three independent contact columns.
A nonzero minor modulo the declared prime proves rank at least three over
the rationals. There are only three columns, hence rank is exactly three.
The reconstructed numerator vector (0,1,1) with denominator 2 is checked
against every integer row, with zero residual. Thus the rational solution
exists and is unique; no claim relies solely on modular consistency.

All 507,510,784 tensor-core product entries are independently replayed by
integer DP4A contractions with zero disagreement. Packing guards pass;
maximum absolute assembled column and right-hand-side entries are 864
and 180. The nonzero right-hand side has 805632 rows. Nonzero contact
column counts are 1061120, 253440 and 735808.

Memcheck, synccheck, ordinary device execution and replay agree in result
and payload SHA-256:

    9aabb639759081e592dcc789b362cb904aec38ed299d0a6daa4904a2d3a0ab84

This is an artifact-bound computational proof in the written conventions,
not a proof-assistant formalization. Independent arithmetic replay checks
contractions of the same factors, not an independent derivation of the
action or its variation. The next unrestricted test must check the full
cubic vertex and the quadratic-fermion transformation, including the
Lorentz compensator for symmetric-vielbein gauge.

## Remaining scope

No unrestricted three-gravitino identity, flux-dependent three-fermion
identity, five-fermion identity, off-shell algebra closure, complete parent
construction, or irreducibility theorem follows from this gauge slice.
