# Source first-jet convention comparison

Source: Ben-Shahar and Guillen, arXiv:2305.19898, explicit expansions
4.21-4.22, 4.26-4.27 and 4.30, with Appendix A and the ancillary spinor
index conventions. https://arxiv.org/pdf/2305.19898

Use the verified rational spinor map B=T/4 and the consistently rotated
charge matrix from the preceding certificate. Construct the source gamma
words of ranks 1,2,3 and 5 directly in its matrix basis, conjugate by B,
and check all 693*1024 resulting coefficients against the physical basis.
Do not merely reuse the physical gamma tables as source input.

The candidate component convention is most compact over Q(i). Put a=1+i:

 theta_source=a B theta,  lambda_source=a B lambda,
 Psi_source=(a/2) B psi,
 epsilon_(metric polarization)=-h/2,  c_source=-i A.

The rank-one bilinear carries -i before the a factors. Upper/lower and
rightmost-charge conventions must be retained separately for rank two.
After the stated phases cancel, the explicit first-jet target coefficients
are the already defined BF and six-times-FB matrices, with

 six FB_h = -3 sum_rho Gamma^(p rho) h_(mu rho),
 J6(F)_mu = eta_mu Gamma^(mu F) -2 contraction_mu Gamma^(F without mu).

The first term is fully antisymmetric and vanishes if mu is in F. The
second includes the oriented four-form contraction. Check every original
three-form potential/derivative channel, including repeated derivative
indices that yield zero F, rather than extracting one favorable four-form
component. Bosonic transformations include all metric and three-form fields.

Required coverage: 709632 gamma-word entries, 2601984 BF entries and
28621824 six-FB entries. No on-shell polarization restriction is used for
this coefficient comparison, although the published superfields themselves
are on shell. A pass compares these first-jet coefficient formulas only;
it is not a statement that the source has an off-shell auxiliary spectrum.

The coefficient witness must be distinguished from a complete verification
of the source recursion and its shorthand conventions. In particular the
source's spinor-index positions and basis-rotation completion remain stated
premises of this comparison. The printed leading bosonic source coefficients
can then be compared under the same map, but higher-theta, inverse-map and
supersymmetry-homotopy claims require further witnesses.
