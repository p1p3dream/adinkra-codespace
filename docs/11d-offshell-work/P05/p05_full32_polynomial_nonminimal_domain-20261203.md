# What the pole-free polynomial nonminimal domain adds to the physical test

Fix the domain before taking cohomology: finite polynomials in the minimal variables (lambda, theta), the conjugate-cone variables (bar-lambda, r), restricted to the generic smooth cone, with r interpreted as an antiholomorphic differential. Use the reduced polynomial functions and forms on that locus, not algebraic torsion supported on a singular stratum. Assign ghost degrees +1,-1,0,0 to lambda,bar-lambda,r,theta, respectively. External component polarizations can be taken over complex scalars. There are no negative powers, distributions, completions, or independent degrees of freedom at the cone boundary in this domain.

## 1. A contraction over the normal parameter, before or after specialization

Write Q_p=d_p+s, where d_p=lambda.D acts on the minimal variables and s is the polynomial differential in the barred variables, sending bar-lambda to r. Define h to contract an r slot with the barred Euler vector: h(r_i)=bar-lambda_i, h(bar-lambda_i)=0, extended as an odd derivation. The Euler vector is tangent to the cone, so this descends to restricted forms. For instance h on the differentiated quadratic constraint bar-lambda Gamma r gives the original vanishing quadratic. With graded tensor signs the ordinary Cartan identity and the separation of variables give
[
 Q_p h+h Q_p=N,qquad N=\deg_{\bar\lambda}+\deg_r.
]
Both parts of Q preserve N, and h has ghost degree -1. Set H=h/N on positive N, and zero on N=0. This is an algebraic operator on each finite polynomial. It gives QH+HQ=1-iP, where P discards positive N and i includes the minimal complex. In particular every closed positive-N summand is an **actual Q-gauge boundary** in the adjacent degree, and no new boundary between minimal classes is created. This does not declare nonclosed fields to be gauge. The identity commutes with base change in the normal parameter and applies to finite polynomial sums with coefficients in that parameter ring. No Hilbert bound for H is invoked.

The [already certified minimal first-normal isomorphism](p05_full32_pure_spinor_full_first_normal_transport-20261203.md) thus transfers, as a cohomology statement, to this polynomial nonminimal domain. It includes all 44 metric, 84 three-form and 128 fermionic polarizations. This is not a result about arbitrary singular or completed field spaces, or about a parity-preserving ordinary off-shell component action.

## 2. Separation on this domain by regulated polynomial test fields

There is also a weak pairing statement stronger than [minimal-input separation](p05_full32_nonminimal_minimal_separation-20261203.md). Use the measure and Gaussian regulator of the [polynomial probe](p05_full32_nonminimal_pure_spinor_high_theta_probe-20261203.md). For a polynomial ghost-three X, let beta=Q_p X be nonzero as a form on the smooth locus. Choose its **lowest nonzero r-degree** m, and a theta coefficient I at that degree with nonzero antiholomorphic m-form beta_I. At some regular point where beta_I is nonzero one can choose a constant ambient complementary antiholomorphic form with ordered index J of length 23-m such that its wedge with beta_I does not vanish. At such a point also choose a projected measure component f_A for which omega_A=f_A Omega is nonzero. Both choices can be made on an open patch.

Strip the momentum factor. Try tests
[
 Y=\theta^{I^c} r^J f_A(\lambda) h_0(\lambda,\bar\lambda).
]
Higher r-degrees of beta now vanish after wedging, lower ones were zero to begin with, and no nilpotent regulator factor contributes. The theta integral isolates beta_I. Up to a nonzero convention sign the remaining functional is integration of h_0 against the nonzero complex measure
[
 d\mu=e^{-\xi}\omega_A\wedge d\bar\lambda^J\wedge\beta_I .
]
All its form factors are restrictions of ambient polynomial forms. Thus this is locally finite even toward the exceptional sets, and the Gaussian gives finite exponential moments of every linear growth rate on the real contour. Some scalar polynomial h_0 has a nonzero integral: otherwise the Fourier transform of this finite measure, embedded in the real ambient vector space, has every Taylor coefficient zero; its entire continuation and uniqueness of Fourier transform would give mu=0. This argument tests polynomial moments of a single explicit finite measure. It makes no density assumption about fields in a completed source norm.

The ghost degree is not freely adjusted after the fact. Under the contour phase rotation, omega_A has weight 23; the coefficient of beta_I has weight 4, and there are 23 barred differentials in total. Hence the measure has weight 4. Only the weight -4 component of h_0 contributes, so retaining it leaves a nonzero answer and makes Y have ghost degree 7-4=3 (r itself has ghost number zero). The test is pole-free. Alternatively a ghost-neutral compact smooth cutoff on a regular patch and its phase orbit avoids all singular boundary issues; the same moment reasoning applies on that support.

Therefore on this field domain, vanishing of the polarized evaluations of Q_p X against all admissible regulated opposite tests forces Q_p X=0 on the regular locus. The converse is immediate. Where opposite-slot gauge independence is required use compactly supported gauge parameters or an independently justified no-flux condition, as in the original probe. Neither this separation nor the algebraic contraction supplies the absolute normalization of the regulated pairing on physical cohomology, controls fields with poles, or proves irreducibility of an ordinary off-shell multiplet.
