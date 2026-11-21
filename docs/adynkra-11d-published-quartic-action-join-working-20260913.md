# Working argument: published quartic action comparison

Status: algebraic reduction written, explicit published bilinear GPU join
implemented but launch/result pending. Do not cite this note as a completed
coefficient certificate.

Source: Bossard, Kleinschmidt and Sezgin, arXiv:1907.02080v3, Appendix C.
https://arxiv.org/pdf/1907.02080v3

The source writes the RS connection as the average of the stationary and
supercovariant connections. Its Pauli coupling likewise averages ordinary
and supercovariant flux. These averages must not be confused with using
the stationary connection throughout the uncorrected RS action.

In our declared conventions, let K be the stationary connection correction,
H the Palatini quadratic form and J=J4/4 its RS current. The previously
verified stationary equation is HK+J=0. Consequently

    (1/2) K^T H K + (1/2) J^T K = 0.

The left side is exactly the Einstein torsion contribution plus the
stationary half of the averaged RS connection insertion. Their cancellation
is algebraic, not an appeal to a numerical sample or a Fierz guess. The
remaining connection contribution is half the hatted insertion, W/2.
The analogous average in the Pauli term gives X/2. Thus, conditional on
the explicit coefficient/convention joins, the published quartic action
is (W+X)/2. An additional stationary T would double-count a cancelled term.

This explains why a necessary gauge-slice solve can select x=0 for T
without contradicting the earlier nonzero torsion-elimination result.
T belongs to the original full-current Palatini action. The source's
averaged-connection action is a different intermediate expression.

Required before promotion to a proof:

1. Full G4/C72/G2 comparison with the source's explicit bilinears.
2. Explicit convention map for the quadratic RS and Pauli terms, including
   barred bilinears and action normalization. A field phase is not enough
   if its Dirac adjoint is silently complex-conjugated.
3. Preserve the distinction between an action coefficient match and an
   independently verified local Noether identity. The unrestricted
   derivative three-gravitino calculation remains mandatory.
4. No claim of the source's complete superspace map, nonlinear algebra
   closure, or Gates scalar-superfield reduction from this comparison.
