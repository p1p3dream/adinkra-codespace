# Scalar quadratic field-content gate and quartic preflight

Status: analytic zero-momentum inventory argument. The subsequent global
lift gate rejects this candidate with the undressed graviton criterion; see
scalar-quartic-graviton-lift-obstruction-20260913.md. The inventory itself
remains correct. This note contains no irreducibility result.
The non-null quadratic Lie result is separately sealed in
results/quadratic_scalar_constraint_comparison_v1/report.json.

## Published inputs

Gates, Hu and Mak, https://arxiv.org/pdf/2002.08502 , section4.3 and
AppendixF give the following multiplicities in U_n=Exterior^n(S_32):

| n | scalar | graviton65 | three-form165 | gravitino320 |
| --- | --- | --- | --- | --- |
| 4 | 1 | 0 | 1 | 0 |
| 12 | 1 | 0 | 1 | 0 |
| 13 | 0 | 0 | 0 | 0 |
| 14 | 1 | 0 | 2 | 0 |
| 15 | 0 | 0 | 0 | 1 |
| 16 | 2 | 1 | 2 | 0 |
| 17 | 0 | 0 | 0 | 1 |

This table only displays four chosen channels, not the entire inventory.
The paper identifies U_17 with U_15 as Lorentz representations. The pinned
PDF in results/scalar_quadratic_constraint_preflight_v1 has SHA256
62587ef23aa92fd30bb7d978cc4e628275a18dd14fcb10fdf2020906638e554c.
These are published representation premises, not newly replayed characters.

## Symplectic contraction is enough for the zero-momentum test

The invariant antisymmetric charge form makes S_32 symplectic. In a
Darboux basis let L be multiplication by the symplectic two-form and
Lambda its contraction. On exterior degree k,

    [Lambda,L] = 16-k.

To see the identity, sum the sixteen independent creation/annihilation
pairs. The usual finite sl2 strings then give maximal rank for Lambda^r:

- it is surjective from degree k to k-2r when k<=16+r;
- it is injective when k>=16+r;
- at k=16+r it is an isomorphism.

For k<2r the target is zero. This is an algebraic finite-dimensional
argument over characteristic zero, not an assumption about a finite run
of ranks. L and Lambda commute with Spin(11), so subtraction of characters
in the surjective range computes an actual kernel representation.

At p=0 the scalar quadratic constraint is a nonzero multiple of Lambda.
Its degree16 kernel has character U_16-U_14. It contains one65 but zero165.
It has no components above degree16, in particular no independent320 at17.

Therefore the last surviving quadratic scalar channel fails the literal
middle-level criterion with independent65 and165 at16 and320 at17.
Combined with the non-null Lie result, all seven homogeneous quadratic
channel subsets fail one of these necessary tests in the stated class.
This is not a theorem excluding every reduction of U: gauge identifications,
derivative-dressed field embeddings, nonhomogeneous operators, compensators,
and characteristic/on-shell constructions remain outside this gate.

## A specific next candidate, not a new parent universe

The unique scalar in Exterior^4(S) is the square of the symplectic bivector.
Take its fully antisymmetrized four-spinor-derivative operator T4. At p=0,
T4 is proportional to Lambda^2. Its kernel has character

    ker(T4)|_k = U_k-U_(k-4),  k<=17,
    ker(T4)|_k = 0,           k>=18,

with negative-degree terms zero. In particular:

- degree16: one65 and one165;
- degree17: one320, since U_13 has no320.

This passes the displayed field-content gate and removes one of the two
three-form copies. It does not establish their actual SUSY linkage, gauge
transformations, or equation dynamics. Many other representations survive.

## Why a global test is indispensable

T4 is NOT simply the square of the quadratic differential operator at
nonzero momentum. Clifford contractions add a scalar proportional to p^2.
At a normalized non-null momentum choose sixteen orthogonal Clifford planes.
Their commuting bivectors B_i have B_i^2=-1. The quadratic generator is
proportional to sum_i B_i, while its fully antisymmetrized square is
proportional to sum_(i<j) B_i B_j. On Fock degree k,

    sum_i B_i = i(16-2k),
    sum_(i<j) B_i B_j = [16-(16-2k)^2]/2.

Thus the pure antisymmetrized quartic has roots k=6 and k=10, not k=8.
Its non-null kernel per simple Clifford module is 2*binomial(16,6)=16016.
On the full scalar U this gives 2^16*16016=1049624576 components.
This analytic canonical Fock count is not a coefficient-level join to a
particular exported T4 producer. No such producer has run yet.

Zero-momentum kernels can be larger than specializations of global
polynomial kernels. Passing a p=0 inventory gate does not imply freely
specifiable local fields, constant rank, or a full off-shell formulation.
The next test must determine which middle-level data actually extend to
nonzero momentum without field equations or inverse differential operators.

Also, scalar operators with the same engineering order can include an
explicit multiple of p^2. The unique scalar in Exterior^4(S) does not imply
uniqueness of the complete fourth-order differential ansatz. Those shifted
constraints must be distinguished from the pure antisymmetrized T4.

## Next bounded deliverable

Pin the exact T4 convention and its p^2 shift, verify its polynomial-symbol
identities, then test extension of the retained middle-level65/165/320
channels. Accept a construction only with actual maps and their gauge
module. Reject this class if those fields cannot extend. Do not describe
the inventory as irreducibility, a prepotential, or new Einstein dynamics.
