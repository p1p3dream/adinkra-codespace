# Leading published recursion: indexed lowering resolves the apparent sign

The indexed source two-form and the ancillary ordinary-matrix shorthand
are different operations. For M_alpha^delta and antisymmetric C,

 T_alpha,beta=sum_delta M_alpha^delta C_beta,delta
             =-(M C)_alpha,beta.

This is the lower-index counterpart of the right-index operation stated
in Appendix A of the bound source. Its adjacent spinor-product convention
uses ordinary multiplication with C absorbed into the rightmost spinor.
Confusing these two conventions creates an apparent discrepancy in the
leading metric term; it is not evidence for a wrong published coefficient.

The producer constructs both operations from the source matrices rather
than assuming their physical gamma signs. It transports by B=T/4 and
restores the two-form factor i^2. All 56320 matrix entries agree with the
indexed physical C Gamma_ab operation. Using ordinary right multiplication
instead is detected in 1760 nonzero entries. The prior shorthand dictionary
remains correct for its explicitly stated ordinary-matrix operation.

## Independent formal exterior-polynomial replay

Write v^a and w^ab for the source vector and two-form shorthand bilinears;
both are odd. With sigma=-1 for indexed versus shorthand two-forms,
the metric part of 2 C_lambda,ab at theta degree one is
sigma(w_a^c epsilon_bc-w_b^c epsilon_ac). The metric h_lambda^a coefficient
is v^b epsilon_b^a/2. Applying the displayed successive C recurrences and
normal-ordering the odd factors gives

 8 U_metric = 3 sigma T(epsilon) = -3 T(epsilon),
 8 U_threeform = -sum v^a v^b v^c c_abc.

An independent path starts directly from the ancillary C_a,lambda,lambda
at theta degree two and applies the last recurrence. Both paths agree
with the displayed leading C_lambda,lambda,lambda expression in every
formal coefficient: 199650 metric slots and 27225 three-form slots.
This calculation does not invoke Fierz relations or a pure-spinor sample.
The alternative sigma=+1 produces 1100 metric discrepancies. A changed
polynomial coefficient is separately detected.

All four modes pass with identical payload SHA256:
437f26cb31f455a2c5c2ef2022a49160caa5c6b3540a1e92677a8aeba61e3b88.
Memcheck 0.475075s, synccheck 0.305115s, normal 0.216113s, replay 0.227319s.
Scientific matrix and coefficient arithmetic is GPU work. Host work is
compilation, orchestration, IO and hashing.

## What remains separate

This resolves the leading bosonic recurrence-to-shorthand sign conversion.
It does not establish a physical field-phase dictionary, identify naive
Taylor coefficients with compensated supersymmetry variations, or modify
the earlier candidate metric phase. In particular, source nabla=D-h D
and h_ab(theta=0)=-epsilon_ab must both be retained in any geometric join.
No new metric sign is silently adopted simply to align source coefficients.
The separate first-momentum three-form curvature factor-four issue is not
resolved by this leading index audit. The unchanged published higher-order
candidate remains failed; only the explicitly modified candidate has the
previous global gauge-equivalence certificate. No author-confirmed error,
complete published superspace comparison, off-shell closure or irreducibility
result is asserted here.
