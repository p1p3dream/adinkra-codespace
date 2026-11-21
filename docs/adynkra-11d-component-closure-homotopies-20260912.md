# Polynomial closure homotopies on the full component fields

Status: both component prototypes passed and were retrieved with verified bindings.
These are not additional suites in the 84-suite physical-resolution seal.

Let Q have the imported BF and FB blocks, with the stored map six_FB=6FB.
For each unordered charge pair define

    C_B=6({Q_a,Q_b}_B-2(C Gamma^p)_ab p_p I),
    C_F=6({Q_a,Q_b}_F-2(C Gamma^p)_ab p_p I).

All fields are retained:231 bosons and352 fermions. No gauge condition,
null momentum substitution or Euler equation is imposed on the input.

## Bosonic gauge witness

For a momentum-linear symmetric tensor S_ab, a constant vector lift of
S_ab=p_a xi_b+p_b xi_a is recovered by

    xi_b=(1/12) sum_a partial_(p_a) S_ab.

For a momentum-linear three-form A=p wedge Lambda, the analogous lift is

    Lambda_bc=(1/9) sum_a partial_(p_a) A_abc.

The GPU applies these recovery formulas to C_B and then checks the entire
identity against the actual gauge map, not only the contracted equation.
The exported lift numerators therefore have denominators72 and54 when
used with the unscaled supersymmetry commutator.

All309920688 residual coefficients vanish. This covers528 charge pairs,
11 formal momenta,231 output fields and231 input fields. Reversing the
gauge-lift sign produces273568 nonzero residuals. Max scaled closure is12;
max lift numerator is108. Both full sanitizers and both ordinary runs
pass, with identical payload SHA256:

    6bf6ee8ae71833f724b5c9733ef6efff87b88a92ee09f6dd6d34dcf44bf56ba2

The BOSGAUH1 payload contains Stats, int64 lift numerators indexed by
charge pair,66 bosonic gauge parameters and231 fields, then the integral
translation coefficients. Source, executable, input and result bindings
are verified locally. The ordinary run took0.476709 seconds including
the runner's per-stage output/hash work.

## Fermionic construction and complete check

Write E(p)=sum_p E_p p_p for the already verified normalized fermionic
Euler symbol C Gamma^(a p b). At a coordinate momentum p=e_p, its kernel
is the pure-gauge vector-spinor supported in the vector slot p.

Construct R_p on the complementary slots u,v!=p by

    (R_p)_uv=eta_p (9 eta_u delta_uv-eta_u eta_v Gamma^u Gamma^v)
                 Gamma^p C^(-1),

and zero otherwise. The proposed checker explicitly tests both
E_p R_p=R_p E_p=9 P_p on every coefficient. The formula follows by
inverting eta_u delta_uv-Gamma^u Gamma^v on the ten transverse vector
slots; their Clifford contraction is10. The pinned C is an orthogonal
signed-permutation matrix, so C inverse is its transpose.

For each output vector slot v, use p0=(v+1) mod11 and p1=(v+2) mod11.
The products C_F,p R_p recover a candidate J9 on all columns other than
p0 using p0, and on the missing p0 columns using p1. Every entry must be
written exactly once. Fix the gauge lift H9 from the p=0 coefficient in
output vector slot0, then test all coefficients of

    9 C_F(p)=p tensor H9+J9 E(p).

If successful, the physical gauge and Euler homotopies are H9/54 and
J9/54. This is a global polynomial verification of the recovered lift,
not acceptance based on the two coordinate momenta used to construct it.

Required coverage is719634432 closure coefficients and2725888 inverse
coefficients. The Euler-sign negative control must be nonzero. All input
conversions, absolute accumulation bounds and integer output conditions
are checked. Both full sanitizers and ordinary replays are required.

## Arithmetic and boundary

Products use exact integer half inputs with bounded float32 accumulation,
with reduced-precision reductions disabled. Bosonic product bounds are
2112 per ordered product; fermionic ordered products are bounded by1392.
The largest subsequent allowed absolute-sum bound is
352*4096*8=11534336, below2^24. Half conversion is accepted only if the
integer round trip is exact. Final residual arithmetic is integral.

These identities reproduce classical closure modulo gauge and equations.
They do not remove the Euler term, supply auxiliary fields, construct
supersymmetry homotopies on every ghost/Noether arrow, or compare a
genome-coordinate source to the full equation complex. They do not prove
an11D scalar-superfield reduction or new nonlinear Einstein dynamics.

## Fermionic result

All719634432 closure coefficients and2725888 inverse coefficients pass.
No input, gamma, coverage or residual guard fails. Max scaled closure16,
max J numerator96, max H numerator108. Reversing the Euler-term sign
produces12730944 residuals. Both full sanitizers and ordinary replays pass.
The ordinary run took0.657452 seconds including per-stage output/hash work.
Payload SHA256:

    76e8081dda72202b5da1225f9df88ac1b668d2eb9d7cfee00e29545630dd715e

FERMEUH1 stores Stats, int16 R_p, int16 J9 and int32 H9. All source,
executable, input and result bindings were verified locally. Later-mode
local payloads are hardlinks created only after matching completed hashes.

## Consequence for dual equation arrows

The imported kinetic compatibility implies E C_F=C_F^T E. Gauge invariance
and the new closure factor then imply E(p)(J9-J9^T)E(p)=0. Evaluate this
polynomial identity at a coordinate momentum e_p and use the verified
left/right inverse to obtain P_p(J9-J9^T)P_p=0. Any pair of vector slots
u,v has a third slot p distinct from both, so these equations cover every
entry. Hence J9=J9^T. This is an algebraic deduction from global identities
and verified inverse maps, not an assumption inferred from a few samples.

Consequently ordinary-transpose dualization gives the compatible central
equation-side homotopy using the same J. Completing the remaining gauge-
for-gauge homotopies and documenting physical graded-adjoint conventions
are still required before promoting a full equation-complex action.
