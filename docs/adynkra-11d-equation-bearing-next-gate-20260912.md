# Next equation-bearing 11D gate

Status: proposed bounded comparison. No new operator certificate.

The four-dimensional polynomial coordinate and action probes now pass.
Do not keep adding small 4D tests while calling that progress on the 11D
prepotential. The next equation-track deliverable must involve an operator
defined before imposing the 11D Euler equations.

## Reuse the existing equation complex

The recovered component complex already contains gauge parameters,
583 field components, their Euler equations and Noether identities.
Use the full field space: 66 symmetric-tensor, 165 three-form and
352 vector-spinor components. Do not substitute the 175|320 generic
field/gauge quotient or the null physical 128|128 solution space.
The Euler operator vanishes on the latter, so it cannot serve as an
unevaluated field-equation operator there.

The existing gauge reducibility tower supplies a candidate full
field/equation complex with dimensions

    1 -> 11 -> 98 -> 583 -> 583 -> 98 -> 11 -> 1.

The right-hand maps require the action-compatible graded formal adjoints
and source normalizations, not just dimensions. Dualized ghost degrees and
physical parity must be recorded explicitly. The displayed inventory is
not a constructed BV complex or a completed supersymmetry action.

## First bounded computation

Use the known linear component supersymmetry laws on all 583 fields.
Construct their action on the Euler equations and gauge parameters, then
check coefficientwise that they commute with the adjacent differentials:

    E Q_fields = Q_equations E,
    Q_fields K = K Q_parameters.

Here Q_equations must be derived from the actual quadratic-action pairing,
including momentum reversal and graded signs, or independently constructed
and compared to that pairing. It is not obtained by declaring E invertible.
Check all 32 supercharges and every formal momentum monomial supported by
the finite source formulas. Determine the exponent bound from the formulas,
not from a handful of evaluated momenta.

This is a linear chain-map test, not off-shell closure on fields. Failure
must first be classified as a convention mismatch, a missing gauge-chain
term or a genuine incompatibility of the proposed laws.

## Only after that gate

Extend the comparison to the remaining gauge-for-gauge and Noether arrows.
Use the existing source-bound Euler-factor witness as input when testing
closure up to explicitly constructed chain homotopies. Its fixed-quotient
identity is not automatically the missing full-complex homotopy.

Then specify a genome-coordinate source and an explicit chain comparison
to this equation complex. Require equation/gauge equivalence, including
zero momentum, without silently dividing by p squared. Keep strict and
homotopy supersymmetry formulations separately labelled.

Success would be an explicit equation-bearing supersymmetry complex and
its adynkrafield comparison. It would reproduce known linearized 11D
dynamics in that formulation, not create new Einstein dynamics, finish
nonlinear supergravity, or prove Gates's scalar-superfield reduction.
The irreducibility/prepotential track remains independent.

## Stopping rule

Stop the first production test after its complete chain-map residual
certificate, with a deliberately broken transformation as a negative
control. Do not launch nonlinear deformations until the full linear
comparison is verified. Reuse existing E/K and component-law coefficients;
first recover their source bindings instead of rebuilding them.

## First actual subprobe queued

cuda/component_susy_gauge_polynomial.cu now constructs the full-field
linear component laws with the pinned Majorana data. The normalizations
are BF and six_FB, matching the prior physical and gauge-quotient tests.
Its first bounded check is the gauge arrow, not the Euler arrow:
Q_fields K=K Q_parameters on all583 field components and98 parameters.

The induced parameter maps are explicit: supersymmetry sends the fermionic
gauge parameter to vector and two-form bilinears, and sends a vector
diffeomorphism parameter to a spinor parameter proportional to
-3 Gamma^(ab) (p_a xi_b-p_b xi_a) in the six_FB normalization.
The two-form gauge parameter contributes no fermionic parameter.

The probe checks all32 supercharges. The fermion-to-boson block has eleven
linear momentum coefficients; the boson-to-fermion block has all66
quadratic monomials. Total coverage is51667968 scalar coefficients.
Flipping the vector gauge-parameter bilinear provides a negative control.
The full BF and six_FB coefficient arrays are exported. All construction
and coefficient comparisons are on GPU. No gauge choice or null-momentum
specialization is applied in this test.

The runner uses the shared GPU lock, both full sanitizers and two ordinary
runs. Its result does not imply E Q compatibility, complete ghost-chain
compatibility, off-shell closure, or an11D prepotential.

The gauge-arrow subprobe passed all51667968 coefficients, with3872
negative-control residuals, maxBF=2 and maxsix_FB=3. Both sanitizers
passed and all four coefficient payloads agree. Source, executable,
Majorana input, logs and coefficient hashes were verified locally.
This establishes the displayed gauge-arrow identity for the constructed
full-field laws. The Euler-arrow comparison remains uncomputed by this
probe, as do higher ghost arrows and off-shell closure.

## Polynomial kinetic-operator probe

cuda/component_susy_euler_polynomial.cu imports the newly verified full
BF and six_FB arrays. It independently constructs polynomial kinetic
symbols: the trace-adjusted linearized Einstein symbol on symmetric
fields, the three-form Maxwell symbol, and C Gamma^(abc) p_b on the
vector-spinor. Symmetric-tensor off-diagonal multiplicities and Lorentz
metric factors are included in the action pairing.

The probe solves one constant normalization for each bosonic sector,
relative to the fermion normalization, then checks the cross identity

    K_B BF = FB^T K_F

at all171730944 quadratic-momentum coefficients. Momentum reversal of FB
and the graded action signs are accounted for when interpreting this as
formal action compatibility. The witness is fixed once, not refitted for
each monomial or supercharge. Vanishing or inconsistent normalizations
must fail the check. It also checks coefficientwise symmetry of the
bosonic quadratic and fermionic first-order matrix symbols.

The two matrix-product terms are computed by batched Tensor Core GEMMs
with exact integer half inputs and float32 accumulation. Reduced-precision
reductions are disabled. The absolute partial-sum bounds are1856 for the
bosonic product and2112 for the symmetrized fermionic product, below2^24.
All input and output bounds, integer-valued results, and integer residuals
are checked. An altered sector numerator provides a negative control.
The monomial loop streams one coefficient matrix at a time.

Both full sanitizers and repeated ordinary runs are required. This is a
prototype comparison of constructed kinetic symbols with the imported
component laws. Its independent join to the historical Euler artifact,
complete ghost complex and off-shell closure remain separate gates.

The kinetic prototype passed all171730944 coefficients. The two factors
are-1/4 and-1/2 relative to the fermionic kinetic symbol. Both sanitizers
and replays pass; the changed numerator produces681120 residuals.
Because the coefficient matrices are symmetric, the checked cross
identity also implies its transpose. Thus the equation transformation
can be written explicitly as the ordinary transpose of the field
transformation, in these kinetic coordinates. This does not assert a
strict supersymmetry algebra on off-shell fields.

A separate source-formula comparison is queued in
results/component_euler_reference_join_v1. It compares4884770 kinetic
coefficients against the recovered curvature/Euler formulas, and checks
5103780 coefficients of E K=0. The historical and pinned Majorana/Clifford
source hashes agree. This is a translated-formula comparison, not an
execution of the historical binary.
