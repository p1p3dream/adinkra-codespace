# Propagation of the connection curvature discrepancy into the theta-five vertex

This supplements the indexed theta-one connection audit. It follows the
linear Rcal branch only. It does not assert that every higher ancillary
coefficient or physical field phase has been checked.

## Linear recursion path

Use the paper's ordinary bilinears v_a=(lambda gamma_a theta),
w_ab=(lambda gamma_ab theta), and r_ab=(lambda Rcal_ab H theta).
They are odd. The theta bilinears below are even. Keep this order when
normalizing products; do not commute two odd bilinears without a sign.

The archived Rcal branch has coefficients along the displayed recurrences:

    Omega(theta1): -1/8,
    h_spinor,spinor(theta2): +1/96,
    h_lambda,vector(theta3): +1/384,
    C_vector,vector,lambda(theta3): +1/384,
    C_vector,lambda,lambda(theta4): -1/1152 for both branches,
    U(theta5): +1/3072 for both branches.

The factors are successively -1/12, 1/4, -1/3 and -3/8 after the
indexed contractions and odd-factor ordering are restored. The C and h
branches share the h_spinor,spinor input. These intermediate coefficients
and their gamma-product order are present independently in hss2,
halphaa3, Cvvl3, Cvll4 and clll5 of the archived ancillary file.

The indexed connection equation requires the first coefficient to be
-1/2 instead. At this order every subsequent Rcal term comes linearly
from that connection input. Therefore every listed Rcal branch coefficient
must be multiplied by four, while the separate Tcal branch is unchanged.
This statement concerns one insertion of H and this fixed theta order;
it is not a prescription for multiplying arbitrary nonlinear products.

## Complete gamma reduction of the two final branches

Before reducing gamma products, the archived curvature contribution is

    U_R = (1/3072) [
      v^a w_ab r_cd (theta gamma^cd gamma^b theta)
      + v^a v^b r_cd (theta gamma^cd gamma_ab theta)].

The antisymmetric theta coefficients of gamma2*gamma1 reduce to gamma3.
Those of gamma2*gamma2 reduce to gamma4 and the scalar contraction;
the intermediate gamma1 and gamma2 theta bilinears vanish by symmetry.
The v3 GPU gate checks all 3717120 matrix entries in these two products,
including every pair of vector indices, both spinor orders and repeated
vector indices. There are zero residuals and 80960 changed-factor controls.
It uses the same actual source gamma matrices as the indexed audit.

Consequently the final three unexpanded Rcal structures have coefficients

    scalar theta bilinear: -1/1536,
    rank3 theta bilinear:   +1/3072,
    rank4 theta bilinear:   +1/3072.

The factor two in the first term comes from contracting the two scalar
Kronecker terms against the antisymmetric r_ab. These are precisely the
three displayed Rcal structures in the archived main.tex. Replacing the
connection by the indexed recurrence result gives instead

    -1/384, +1/768, +1/768.

Expanding Rcal gives the previously specified six-curvature-term change
in the eleven-term four-form candidate. That candidate already has the
separate global rational gauge-plus-ideal comparison certificate. This
new result explains why that particular change arose from the recurrence;
it does not turn the unchanged printed expression into a valid one.

## Boundaries

No Fierz identity or pure-spinor sample is needed for this branch
propagation. The previous global candidate comparison still supplies the
pure-spinor quotient statement. The torsion branch, full physical
supersymmetry compensation, all higher theta coefficients, the non-minimal
measure and coupling normalization are not newly certified here.
The conclusion is an indexed internal discrepancy in the archived v1
formulas, not an author-confirmed erratum. Original source files and
previous negative receipts are retained without modification.
