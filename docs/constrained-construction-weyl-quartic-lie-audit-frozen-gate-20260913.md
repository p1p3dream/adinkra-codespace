# Exact quartic coefficient Lie-convention audit

This gate preserves the sealed quartic and its numerical reports. It tests a
previously unbound source-coefficient covariance claim, after the complete
scalar projection produced a physical graviton with the conjugate polarization.

Use the actual saved LC from FK256J01. Its all36 physical/Fock Lie joins give
LC=2L and coefficient action [K,g_i]=sum_j L_ji g_j. Apply this action by the
exterior derivation to all35960 fixed quartic coefficients, without changing
the quartic or the physical expected input.

For physical plane(2,3), the declared vector image of canonical v2 is
(e2+i e3)/2. Therefore h=v2² has J2 eigenvalue+4i. The doubled LC action must
give +8i times the quartic. Also export the comparison with -8i as a diagnostic,
not a replacement expectation.

The positive simple-root operator is
J2(2,4)-i J2(2,5)+i J2(3,4)+J2(3,5), which kills this highest polarization.
Its LC indices are1,2,8,9. Test the complete residual, as well as the opposite
root only for diagnosis. A failed intended Cartan identity already disproves
the claimed interface. No altered expected polarization is accepted post hoc.

Inputs are immutable and bounded: LC Gaussian entries<=16, quartic numerator
<=48. Each output has at most64 replacement terms and at most4 LC summands,
so signed64 is ample. All arithmetic is GPU integer arithmetic. This is an
exact convention audit, not a new source search or a physical-retention proof.
