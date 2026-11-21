# Exact connection and flux convention join

The actual sixFB array has connection/rank-five/rank-three coefficients
[-3,1,-2] in the contract's covariant basis. Every unrestricted metric
coefficient (8,177,664 checks) and every unrestricted four-form coefficient
(3,717,120 checks) matches. No gauge, trace or physical-state restriction
is needed. The nonzero controls number 38,720, 73,920 and 42,240.

Thus the physical metric contribution is -T/2, twice the linear
spin-connection action in the declared symmetric-vielbein convention.
The covariant leading-fermion transformation is consequently

 delta psi_mu = 2 nabla_mu epsilon + J_mu(F) epsilon,
 J_mu(F) = [Gamma_mu^{abcd} - 8 delta_mu^a Gamma^{bcd}] F_abcd / 144,

where the first gamma is fully antisymmetric of rank five, with its mu
index lowered. The unit sorted four-form coefficients are 1/6 and -1/3.
This formula uses the bound component parameter scale, not an imported
published phase or coupling normalization.

All four validation modes agree on payload
f69db2917e48e6cfc528814d27e36e3908b6fe53fcffc2d78b768fcf916fa7d2.
Normal execution takes 0.292 seconds; replay 0.294 seconds. The diagnostic
producer separately reports whether its ansatz matched; the seal must
require zero metric and flux residuals, not merely diagnostic completion.

The comparison fixes the stated bosonic-background covariant ansatz.
It does not determine the additional quadratic-fermion transformation
terms or prove the full nonlinear supersymmetry algebra.
