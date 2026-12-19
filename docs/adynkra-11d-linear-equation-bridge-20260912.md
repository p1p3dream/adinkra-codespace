# Polynomial 11D field, gauge and equation compatibility

Status: three bounded GPU prototypes passed, not an added certificate suite.
The historical executable was not replayed. Its recovered formulas were
translated and compared coefficientwise.

## Exact objects

Let T=C[p_0,...,p_10]. The field space is the free T-module on

    h_ab:66, A_abc:165, psi_a:352.

The parameter space has xi_a:11, Lambda_ab:55 and epsilon:32 components.
The gauge map is the standard symmetric gradient, exterior derivative
and spinor-valued gradient. No gauge choice or Euler equation is imposed
on the input fields.

The imported supercharge matrices have blocks

    Q_alpha = [[0, BF_alpha], [FB_alpha, 0]],

where BF is constant and FB is linear in formal momentum. The stored
fermion-from-boson arrays are six_FB=6 FB. Their pinned Majorana and
charge-conjugation conventions are bound to the existing basis receipt.

The gauge probe constructs the induced parameter transformations and
checks Q_alpha K=K Q_parameters,alpha at all51667968 coefficients.

## Kinetic and historical Euler coordinates

Write H for the trace-adjusted Ricci symbol with the sign used by the
new kinetic constructor, and A for the three-form Maxwell symbol.
Let M_h be diagonal, with entry eta_a eta_b times1 for a=b and2 for a<b.
Let M_A have diagonal entries eta_a eta_b eta_c on increasing triples.
The unnormalized stored bosonic kinetic matrix is diag(M_h H, M_A A).
The fermionic matrix is C Gamma^(abc) p_b.

The full coefficient comparison fixes the bosonic action factors to-1/4
and-1/2 relative to the fermion factor1. Denote the resulting block
diagonal kinetic operator by E_new.

The recovered historical Euler formulas use-Einstein-sign H, the same
Maxwell A, and Gamma^(abc) p_b without the leading charge conjugation.
Consequently the precise output-coordinate relation is

    E_new = L E_history,
    L = diag((1/4) M_h, (-1/2) M_A, I_11 tensor C).

L is constant and invertible. This changes neither the field variables
nor the equation kernel, including at zero momentum. The comparison
checks4884770 coefficients against independently expanded curvature
contractions, with all metric, trace and ordering factors explicit.
Historical and pinned Majorana/Clifford source hashes agree.

## Equation covariance

The kinetic probe checks every quadratic coefficient of

    E_B BF_alpha = FB_alpha^T E_F.

The bosonic quadratic coefficient matrices and the fermionic linear
coefficient matrices are symmetric under ordinary matrix transpose.
Transposing the displayed identity therefore also gives

    E_F FB_alpha = BF_alpha^T E_B.

Thus, in kinetic coordinates,

    E_new Q_alpha = Q_alpha^T E_new.

In historical equation coordinates the corresponding transformation is
L^(-1) Q_alpha^T L. This is polynomial because L is constant. Ordinary
transpose here is a coefficient-matrix operation. Formal integration by
parts also reverses momentum; the graded action convention accounts for
that reversal on the derivative-bearing fermion-from-boson block.

The reference probe separately checks5103780 coefficients of E_new K=0.
Together with Q K=K Q_parameters, this provides a supersymmetry-compatible
field/gauge/equation diagram. The equation module is not first restricted
to its solution space, so this is genuinely an equation-bearing object.

## Evidence

| Probe | Coefficient checks | Negative-control residuals |
| --- | ---: | ---: |
| component_susy_gauge_polynomial_v1 | 51667968 | 3872 |
| component_susy_euler_polynomial_v1 | 171730944 | 681120 |
| component_euler_reference_join_v1 | 4884770 + 5103780 | 2310 |

All three passed full memcheck and synccheck and two ordinary runs.
Every four-mode payload agrees. Sources, binaries, inputs, logs and
payload hashes were retrieved and verified locally.

The kinetic products use exact integer half inputs and bounded float32
Tensor Core accumulation, not tolerance tests. The reference and gauge
comparisons use exact integer coefficients. Hosts perform IO, compilation,
source binding and hashing, not the coefficient calculations.

## What remains

This does not construct a full ghost/Noether-chain supersymmetry action,
its closure homotopies, an adynkrafield source comparison, or an off-shell
auxiliary completion. The established component closure defect and Euler
factor remain separate inputs, not proofs of those missing chain maps.

This reproduces and connects known linearized 11D dynamics in explicit
polynomial coordinates. It is not a new nonlinear extension of Einstein's
equations, a decomposition of scalar U, or an irreducibility theorem.
The prepotential track remains a separate constrained/gauge construction
problem. Do not replace that problem with the successful component checks.

## Analytic continuation: ordinary coefficient-complex extension

The subsequent note adynkra-11d-equation-complex-transpose-extension-20260912.md
extends the individual transformations across the reducibility arrows and
ordinary-transpose dual arrows without new coefficient arithmetic. This
uses the explicit zero action on two-form gauge parameters. It constructs
a coefficient-module chain diagram, not a graded BV-action certificate.
Closure homotopies, formal-adjoint conventions and source comparison are
still open; the outer zero transformations cannot themselves realize
nonzero translations.
