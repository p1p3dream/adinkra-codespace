# The regulated polynomial test space separates every minimal Euler output

On the smooth generic locus of the reduced 11D pure-spinor cone, the [explicit high-theta detector](p05_full32_nonminimal_pure_spinor_high_theta_probe-20261203.md) extends to every component-ghost-zero **minimal polynomial** input. Fix a momentum p and use the opposite momentum in the test. Write the free Euler output as
[
 Q_p X=\sum_I u_I(\lambda)\,\theta^I,
]
where each coefficient is homogeneous of degree four in the commuting pure spinor. For polarization coefficients with parity, test their ordinary scalar components separately. Interpret polynomial equality here as equality of functions on the reduced cone, not of distributional data supported on its singular locus.

If the output is nonzero, choose I such that u_I is nonzero on the generic smooth locus. With the actual [nonminimal measure](https://arxiv.org/pdf/0912.1814) and conventions of the linked probe, let omega_A=f_A Omega be its ambient 23-form components, and set
[
 Y_I=\operatorname{sgn}(I)\,\theta^{I^c}
       \overline{u_I}(\bar\lambda)\sum_A f_A(\lambda)\,\overline{\omega_A}(r).
]
Here conjugation is on scalar coefficients and replaces lambda by the independent barred coordinate in the polynomial; it becomes ordinary complex conjugation on the chosen integration contour. The selector is allowed to depend on the candidate. It is a pole-free polynomial of ghost number 7-4=3 with r-degree 23. Overall orientation or polarization signs can be fixed independently. As in the one-component test, r saturation leaves only the constant term of the nilpotent part of the regulator. Theta saturation now selects **exactly** u_I: no other exterior monomial wedges with the indicated complement to the full theta volume. The stripped kinetic evaluation is consequently, up to fixed nonzero normalization,
[
 \int e^{-\lambda\bar\lambda}|u_I(\lambda)|^2
        \sum_A i^{23^2}\omega_A\wedge\overline{\omega_A}.
]
It is strictly positive because the nonzero coefficient and nonvanishing measure overlap on a smooth open set. It converges there and across the exceptional set in the sense of integration on the regular locus: each density is the restriction of a constant ambient form, with polynomial weight of radial degree eight and Gaussian decay. The same compactly supported, no-flux patch option applies if that is the chosen test domain.

Conversely Q_p X=0 makes every kinetic evaluation zero. Therefore, **on these minimal polynomial inputs, being invisible to all admissible regulated polynomial variations is equivalent to Q_p X=0 on the reduced cone.** This is a statement before quotienting by gauge. Exact variations are Q-closed, but the kernel need not consist only of gauge variations; its quotient is the separate physical cohomology question. Nor does separation give a bounded inverse, a normal pole, nondegeneracy for arbitrary nonminimal inputs, or a local irreducible multiplet of ordinary fields.

The next test measures a normal pole rather than field separation: a null class [X] should have a nonzero first normal image [(partial_delta Q)X] in the next cohomological degree. This image is well-defined because differentiating Q²=0 makes it closed on a closed input and makes a change by an exact input exact at the target. A nonzero image forbids a first-order closed lift of that class. Its physical normalization and the rest of the multiplet require a comparison with the actual gauge-reduced Euler maps.
