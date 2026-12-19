# Next equation-sector prerequisite: the h psi psi vertex

Status: proposed covariant construction and finite gauge test, not a result.

Use the coordinate-index torsion-free Rarita-Schwinger density

  (1/2) e psi_mu^T C Gamma^{abc} e_a^mu e_b^nu e_c^rho
        (partial_nu + (1/4) omega_nu,de Gamma^{de}) psi_rho.

The Christoffel contribution on psi_rho vanishes against antisymmetry in
nu,rho. Torsion corrections start at four fermions and are not part of the
h psi psi cubic coefficient. Overall normalization must be joined to the
bound free Euler kernel and then the cubic supersymmetry tests; it is not
imported from a paper's spinor convention.

Take e_mu^a=delta_mu^a+(1/2)h_mu^a. To first order,

  delta(e Gamma^{mu nu rho}) = (1/2)tr(h) Gamma^{mu nu rho}
    -(1/2)[h^mu_a Gamma^{a nu rho}+h^nu_b Gamma^{mu b rho}
                                 +h^rho_c Gamma^{mu nu c}],
  omega_nu,ab=(1/2)(partial_b h_nu,a-partial_a h_nu,b).

At the existing complex noncollinear momenta p+k+r=0, let M_h(t,k)
be this first-order density acting on a right gravitino of momentum t.
The two-fermion coefficient is the antisymmetrization
M_h(r,k)-M_h(p,k)^T, with the factor1/2 from the action retained separately.
Do not replace this by an untransposed single ordered contribution.

First finite test: take h in the complete44-dimensional transverse-traceless
basis at k=q, the left gravitino p_mu epsilon, and the right gravitino in
the bound128-dimensional physical basis at r. All44*32*128 complex gauge
Ward coefficients must vanish. Keep inverse-vielbein and spin-connection
columns separate so an omitted term is detected, not hidden by a zero
amplitude. A successful test alone does not fix the overall coefficient or
certify the remaining h,A,psi and h,h,psi supersymmetry sectors.

The covariant Rarita-Schwinger action is a known benchmark, not a proposed
new interaction. See Becker et al., section2.1, equation2.1:
https://arxiv.org/pdf/1709.07024. Its gamma and field normalization is not
assumed to coincide with the component payload without an explicit join.
