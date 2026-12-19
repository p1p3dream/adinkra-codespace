# Mixed-degree source-inclusion benchmark

Take four independent commuting lambda variables and four odd eta variables,
with D=sum lambda_i^(d_i) partial_eta_i, where each d_i is either 1 or 2.
The intermediate differential is k+D with k=lambda partial_theta. Test all
16 degree assignments and all 16 eta-subset inputs. Every intermediate
coefficient is stored as a reduced rational on the GPU.

For each input, compare the recursive finite inclusion with the independent
closed product obtained by replacing each eta_i with
eta_i-lambda_i^(d_i-1) theta_i. Expand all 256 theta/eta subset slots,
including structural zeros, in canonical theta-then-eta order. Polynomial
lambda factors are fixed by the removed eta subset. Their derivatives
under b vanish because the corresponding theta_i is already present.

The recurrence explicitly includes the super sign from moving D through
the existing theta factors, the eta-contraction sign, and the sign from
inserting a theta at the front and reordering it. The Euler denominator is
the sum of the degrees of the removed eta variables, not twice the step.

All 65536 coefficient slots agree. Replacing the denominator by twice the
step produces 671 residuals. Removing the D/old-theta super sign produces
512 residuals. The two four-step factors used in the gravitino circuit
are separately reduced to 8/105 and 4/105.

Memcheck, synccheck, normal execution and replay pass. Normal time is
0.182059s and replay 0.187991s. Payload SHA256:
83b4a5dff1fa08557736bee0454d8d904a9073d59e338e1741cf15171941788d.

This is an independent small-model check of the mixed-degree factors and
signs. It is not an expansion of the 11D source, nor a published-source
normalization or irreducibility certificate. The accompanying two-path
11D formula is an analytic specialization of the finite comparison proof.
