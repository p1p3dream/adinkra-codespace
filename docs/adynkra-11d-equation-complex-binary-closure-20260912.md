# Binary supersymmetry closure on the polynomial coefficient complex

Status: bounded component and reducibility prototypes passed and retrieved.
Not included in the separate 84-suite on-shell-resolution seal.

Use the ordinary coefficient complex and individual transformations from
adynkra-11d-equation-complex-transpose-extension-20260912.md:

    T -> T^11 -> T^98 -> T^583 -> T^583 -> T^98 -> T^11 -> T,
       s       r        K         E         K^T       r^T       s^T

    q=(0,0,Q_g,Q_f,Q_f^T,Q_g^T,0,0).

This note uses ordinary coefficient transpose at the same momentum.
It does not identify that operation with the physical graded formal adjoint.

## Homotopy identity

For each of the528 unordered charge pairs, put

    C_i={q_a,q_b}_i-2(C Gamma^p)_ab p_p I_i.

The field witnesses already give C_field=K H+J E, with zero bosonic block
in J. The fermionic J is symmetric. The new reducibility producer
constructs H2:T^98 -> T^11 and H3:T^11 -> T, and checks

    C_parameters=r H2+H K,
    C_vector=s H3+H2 r,
    C_scalar=H3 s.

All are polynomial identities at every formal momentum, including zero.
The new producer also checks every coefficient of J=J^T directly.
Ordinary transpose then gives the right-hand identities. Thus the maps

    h=(H3,H2,H,J,H^T,H2^T,H3^T)

on consecutive backwards arrows satisfy C=d h+h d on the entire displayed
coefficient complex. Individual q chain compatibility is inherited from
the previous polynomial field/gauge/Euler checks and reducibility formulas.

## Actual recovery formulas

Use the common denominator216 for the field-to-parameter lift H: multiply
the bosonic vector numerator by3, the two-form numerator by4, and the
fermionic gauge numerator by4. Compute

    R216=216 C_parameters-(216 H) K.

Its vector and spinor parameter rows must vanish. Recover H2 from its
two-form rows using sum_p partial_(p_p) R216_(p,b). This exports H2 with
denominator2160, since contraction of p wedge v gives10v in eleven
dimensions. Check every coefficient of10 R216=r numerator(H2).

Next compute R2160=2160 C_vector-numerator(H2) r. Contraction against the
gradient gives11 times the scalar lift, so H3 has denominator23760.
Check the full vector identity and the final scalar identity separately.
No momentum inverse or generic-momentum quotient is used.

## Evidence

component_reducibility_closure_homotopy_v1 passed:

| Check | Coefficients |
| --- | ---: |
| Fermionic parameter closure | 5947392 |
| Bosonic parameter/reducibility closure | 25299648 |
| Vector gauge-for-gauge closure | 702768 |
| Scalar terminal closure | 5808 |
| Euler homotopy transpose symmetry | 65421312 |

All residuals and gamma guards are zero. The reversed reducibility-lift
sign produces39040 residuals. Max parameter residual numerator is432.
Both full sanitizers and both ordinary runs pass. Every payload agrees:

    65f1d2cfce19cd749a5094e214a641a8bfb8cb735e5ebe0eb11ef0e0d09d66cd

GHSTHOM1 contains Stats, int32 H2 numerators and int64 H3 numerators.
All source, executable, input, log and payload bindings were retrieved
and verified locally. This new producer uses exact integer GPU kernels;
host work is compilation, IO, hashing and supervision.

## Stopping rule for the component baseline

The bounded component binary-closure milestone is complete. Do not
automatically start more component spot checks or nonlinear deformations.
The remaining meaningful tasks are:

1. Join the coefficient convention to the physical ghost/antifield parity,
   pairing and formal-adjoint convention explicitly.
2. Construct and check any required higher-charge coherence homotopies.
3. Build an actual superfield/adynkrafield source comparison, preserving
   zero-momentum cohomology and the stated locality category.

This complex has rightmost cokernel T/(p), so it cannot be declared
quasi-isomorphic to a chosen physical-module resolution just from their
generic physical dimensions. That comparison is a separate calculation.

The nonzero Euler homotopy remains. This is not an off-shell auxiliary
completion, scalar-U reduction, irreducibility theorem or new nonlinear
extension of Einstein dynamics. The prepotential/Bianchi track remains
independent and is not replaced by the successful component baseline.
