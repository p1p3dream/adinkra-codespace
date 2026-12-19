# Algebraic extension of the linear equation diagram

Status: analytic consequence of the three polynomial component probes.
Not a new GPU suite, a BV-action certificate, or a closure certificate.

## Coefficient-module convention

Work over T=C[p_0,...,p_10], with ordinary coefficient transpose at the
same formal momentum. Let K be the verified 583-by-98 gauge map and E
the normalized 583-by-583 kinetic symbol. The completed probes establish

    E K=0, E^T=E,
    Q_f K=K Q_g,
    E Q_f=Q_f^T E.

These equations concern each of the 32 component transformations.
They do not state their supersymmetry anticommutators.

Let r:T^11 -> T^98 have only its two-form parameter component nonzero:

    (r v)_ab=p_a v_b-p_b v_a.

Let s:T -> T^11 be (s u)_a=p_a u. Commuting momentum variables give
r s=0 and K r=0 by antisymmetrization. These are the existing three-form
gauge-for-gauge arrows, not new field-level gauge images.

The explicit Q_g in component_susy_gauge_polynomial.cu annihilates the
entire two-form parameter summand: ghost_fermion returns zero for every
parameter index at least11. Consequently Q_g r=0, not merely modulo K.

## Entire coefficient complex

The following ordinary polynomial coefficient complex is therefore defined:

    T -> T^11 -> T^98 -> T^583 -> T^583 -> T^98 -> T^11 -> T
       s       r        K         E         K^T       r^T       s^T

Every consecutive composition is zero. On its eight positions, set

    q=(0,0,Q_g,Q_f,Q_f^T,Q_g^T,0,0).

Every arrow d_i obeys d_i q_i=q_(i+1) d_i. The two central identities
are the verified GPU identities above. The other identities follow from
Q_g r=0, r s=0 and ordinary transpose. No matrix inverse is introduced,
and the statement holds at zero momentum too.

This is an explicit extension formula, not an additional independent
coefficient replay. It does not assert exactness of this complex.

In fact the rightmost cokernel is already T/(p_0,...,p_10), since the
last arrow is the row (p_0,...,p_10). This is nonzero and supported at
the momentum origin. A comparison with a physical-module resolution
must account for it, not declare the two complexes quasi-isomorphic
from their generic or null-momentum physical dimensions. Removing it
by localization would change the stated locality/zero-mode problem.

## What this avoids, and what it does not finish

There is no need to perform another large GPU multiplication simply to
transpose an already verified equality or to check zero on an explicitly
zero block. An exported full-complex artifact should instead bind these
formulas and the existing source/payload receipts.

Ordinary transpose is not the graded formal adjoint of a differential
operator. Interpreting this coefficient complex as the physical
ghost/antifield complex still requires explicit parity shifts, momentum
reversal, pairings and their signs. This note does not silently replace
that convention check with the dimensional inventory.

Most importantly, the operators q are not yet a supersymmetry algebra
action on the complex. For example their anticommutators vanish on the
outer scalar positions, whereas a nonzero translation polynomial does
not. That discrepancy requires actual chain homotopies, even though the
individual transformations are chain-compatible. The higher action on
the separate on-shell physical resolution cannot simply be copied here.

The next substantive equation-track calculation is a comparison with
that resolution or a direct closure-homotopy construction on this
equation complex, with the total parity convention fixed first. It is
not another test of the already established field-level E K identity.
