# Complex opposite-root fermion pairing: all six coefficients

The [equation comparison](six-root-fermion-equations-20261202.md) calibrated the field coordinates using two future null directions. Those momenta were not negatives of one another. This separate test builds the negative-root embedding from the conjugate unit bosons at the *negative* calibration momenta. It retains the same native component conventions for the two root copies. Both field embeddings have full rank and pass the different-axis holdout before opening the gravitino kinetic.

Write V+ and V− for the constant embeddings so obtained. For a pair of independent complex Grassmann modes in opposite root channels, use an ordinary transpose on the test mode, not a Hermitian transpose on the positive-root embedding. With lower spinor indices and upper isospin indices, set S=epsilon ⊗ J^(-1), epsilon12=+1, and P=diag(S,S) in (lambda,Psi) order. J is the spin pairing already fixed by the slice Clifford frame. For every momentum axis a=0,1,2,3,4,7 the literal stored Rarita coefficient and the previously fixed native fermion equation coefficient obey

    V−ᵀ R_a V+ = −2 P N_a.

The -2 refers to the raw stored Rarita coefficients and this explicitly ordered pairing, not a ratio of physical real actions. There is no general left matrix to fit here. Exchanging both field slots, transposing, and reversing the derivative momentum gives the Grassmann exchange minus sign. The six residuals vanish. The comparison establishes proportionality of the two complex bilinear symbols with one scalar, not just equality of their kernels.

This check does not calibrate the physical real Majorana involution, the external Fourier/Grassmann action prefactor relative to the bosonic action, or the sign of a fermionic residue. Substituting Hermitian conjugation for the paired transpose would require precisely that additional real-structure identification.

[Receipt](six-opposite-root-form-20261202.json) and [checker](../../../scripts/offshell11/p05_six_opposite_root_form.py).
