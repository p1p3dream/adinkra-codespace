# Off-shell algebraic F-squared fermion Ward contract

The complete physical cubic benchmark is finished. The next bounded step
removes its physical-polarization and null-momentum restrictions in the
algebraic F^2 epsilon psi sector. This is not a new coupling fit.

At a spacetime point, let each four-form field strength be arbitrary in
Lambda^4(11), dimension 330. Let the gravitino be arbitrary in the full
352-dimensional vector-spinor space, and epsilon in the full spinor 32.
The polarized identity has 330*330*352*32 = 1,226,649,600 real coefficients.
Complexification follows by linearity. No Euler equations, gamma-trace,
transversality or special momenta are imposed.

Extract the algebraic sixFB_F map from the already bound polynomial map:
for ordered a<b<c<d, differentiate A_bcd in direction a. The other three
choices must give the same map with the exterior-derivative sign. Check
all choices rather than choosing an unverified index convention.

Use the full Pauli Mhat(F) and the metric/three-form BF variations from
the existing bound arrays. Include the trace part of the four-form stress
tensor. In the previous normalization, every coefficient must satisfy

  6 H(F1,F2;epsilon,psi)
    - P(F1,F2;epsilon,psi)
    - 12 C(F1,F2;epsilon,psi) = 0.

Here P includes both polarized Pauli variations, H is the full stress
contribution and C is the epsilon-tensor Chern-Simons contribution.
This is the same fixed identity as the physical A,A,psi test, now on the
entire algebraic field-strength and vector-spinor spaces.

Use one exact real int8/int32 tensor-core contraction and its transpose
under interchange of F1,F2. Replay every raw contraction with DP4A. Verify
all final rows and the Pauli matrix antisymmetry. Export compact factors
and supports, not a multi-gigabyte redundant final zero matrix.

A pass verifies this off-shell algebraic sector only. Derivative sectors,
nonlinear transformation corrections, quartic terms, the full BV master
equation, auxiliary-field completion and irreducibility remain separate.
