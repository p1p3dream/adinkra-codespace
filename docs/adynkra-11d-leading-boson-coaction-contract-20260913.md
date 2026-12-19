# Leading boson-input supersymmetry homotopy and first-momentum dependency

The leading fermion-to-boson coaction is now globally certified. Before
claiming a first-momentum boson-to-fermion comparison, export the leading
boson-input homotopy J_B^(0). Omitting it from the next momentum equation
would test the wrong residual.

The finite comparison is qsrc Phi - Phi qC = Q J - J d,
with qsrc=partial_theta+s_theta(p) and Q=k-t(p). On bosonic field inputs,
d begins at p^2 and qC_B is the momentum-linear FB block. Thus the first
coefficient equations are

    partial_parameter Phi_B^(0) = k J_B^(0) mod I,
    partial_parameter Phi_B^(1) + s_parameter(p) Phi_B^(0)
      - Phi_psi^(0) FB_parameter(p)
      = k J_B^(1) - t(p) J_B^(0) mod I.

Do not infer the second equation from separate field-shape normalizations,
and do not discard the t J_B^(0) term. Homotopy choices matter here.
The first bounded task is the exact finite inventory for the first equation.

Input W=S_parameter tensor (Sym^2 V plus Exterior^3 V), dimension 7392.
Internal degree five, target Gamma_3 tensor Exterior^2 S, gauge
Gamma_2 tensor Exterior^3 S, previous S tensor Exterior^4 S and Exterior^5 S.
There is no homology in the target position, but the gauge position contains
the spinor gauge-parameter homology. Count Hom(W,S) independently; expect two
channels, metric trace and the Gamma^3 contraction of the three-form.
Consequently the gauge image bound is

    gauge_quotient - previous_dimension + initial_dimension - Hom(W,S).

The subtraction of gauge-space homology is required. The prior internal-
degree-six formula cannot be copied unchanged. A later image minor must
attain this bound before claiming a complete closed target certificate.

GPU histogram enumeration and an independent exterior dynamic program
supply all counts. Cache the W weight table on device so the large tensor
histograms do not repeatedly unrank the three-form representation. Host
work remains compilation, IO and hashes. This inventory by itself is not
a homotopy witness, first-momentum equivariance, or an irreducibility result.
