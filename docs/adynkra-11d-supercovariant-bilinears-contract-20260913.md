# Derive the bilinear supercovariant flux and connection corrections

Use the actual bosonic BF maps and the recovered inhomogeneous fermion
variation delta psi_mu=2 partial_mu epsilon. Require cancellation of every
partial epsilon times psi term, without imposing field equations.

For the flux, D_F[i,j] is the parameter-derivative coefficient in
d(BF_A epsilon psi), with i the derivative-vector/spinor pair and j the
remaining gravitino component. Verify it is antisymmetric, including all
diagonal entries. Then define, on i<j,

 Fhat = F + (1/2) sum G2_F[i,j] psi_i psi_j,  G2_F=-D_F.

Its variation from delta psi=2 partial epsilon cancels D_F exactly.

For the connection use a general, not pre-fixed symmetric, vielbein
variation delta v_mu,a=epsilon C Gamma_a psi_mu. First verify that its
symmetric part is precisely the actual metric BF map. The linear
Levi-Civita connection is

 omega_mu,ab = [partial_mu(v_ab-v_ba)
 + partial_b(v_mu,a+v_a,mu)-partial_a(v_mu,b+v_b,mu)]/2.

Let D2_omega be twice its partial-epsilon coefficient. Verify full
antisymmetry in i,j and define

 omegahat = omega_LC + (1/4) sum G4_omega[i,j] psi_i psi_j,
 G4_omega=-D2_omega.

Check every coefficient in both cancellations. Export all bilinear
coefficients. Compare this supercovariant connection correction to the
stationary Palatini connection, but do not require them to agree or
silently replace one with the other.

These are uniquely determined bilinear corrections within the no-derivative
class for cancelling these parameter derivatives. They do not by themselves
prove the full nonlinear transformation law or quartic action invariance.
Their use in a candidate quadratic-fermion delta psi must still pass the
higher-fermion Noether identity.
