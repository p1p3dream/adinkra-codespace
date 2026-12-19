# First-order gamma-traceless constraint on one vector superfield

Status: analytic finite-type proof. No new GPU coefficient replay is
claimed by this note. The gamma-trace target is a separate numerical gate.

## Class

Take one ordinary vector superfield U_a(theta,p) with 32 odd coordinates.
Impose the entire irreducible 320 target in V tensor S=32+320 to vanish:

    P_320(D U)=0.

No compensator, gauge quotient or partial Lorentz-channel constraint is
included. The kernel is invariant under the supercharges Q because they
anticommute with the flat covariant derivatives D.

Identify the spinor dual using charge conjugation. Write B_a=C Gamma_a,
which is symmetric. The constraint is equivalent to existence of a spinor
chi satisfying

    D_alpha U_a = (B_a)_(alpha beta) chi_beta.

Overall normalization of the injection is irrelevant here.

## Zero-momentum integrability closes at the second derivative

At p=0, D_alpha=partial_theta_alpha. Anticommuting two derivatives gives,
with X_(beta gamma)=partial_gamma chi_beta,

    B_a X + X^T B_a = 0 for every a.

Choose a timelike index 0, so B_0 is invertible. The equation for a=0
eliminates X^T from all other equations and yields

    [X, B_0^(-1) B_i]=0, i=1,...,10.

The ten matrices M_i=B_0^(-1) B_i=Gamma_0^(-1) Gamma_i
anticommute and square to the identity in an orthonormal Lorentz frame.
Their 1024 distinct Clifford monomials span End(S). One direct proof of
linear independence is trace orthogonality: every nonempty monomial has
zero trace, because conjugation by a suitable M_i reverses its sign;
the product of distinct monomials is another nonempty monomial up to sign.
Each monomial squares to plus or minus the identity, giving nonzero
self-pairing. Since dim End(S)=32^2=1024, they form a basis.

Thus X commuting with every M_i must be scalar. Substituting X=c I
into the B_0 equation gives 2c B_0=0, hence X=0 in characteristic zero.
Therefore chi is independent of theta and

    U_a(theta,0)=u_a+(B_a)_(alpha beta) theta_alpha chi_beta.

The zero-momentum kernel has total dimension 11+32=43, supported only in
theta degrees 0 and 1. In particular, there is no degree-16 graviton.

## The same constraint has zero kernel at every nonzero momentum

Fix any nonzero momentum p and consider the finite matrix of the
constraint at momentum t p. Its entries are polynomial in t. Kernel
dimension at generic t is at most its value 43 at t=0, by matrix-rank
semicontinuity. Scaling theta by a square root of t conjugates D(t p)
to a nonzero scalar multiple of D(p). Thus all nonzero t on this ray
have the same kernel dimension, which is at most 43.

On this kernel the 32 Q generators obey the Clifford relation with
symmetric form C Gamma(p). If p is non-null, the form has rank 32; its
Clifford algebra contains Mat_65536, so any nonzero module has dimension
at least 65536. If p is nonzero null, Gamma(p) has rank 16: choose a null
q with p.q nonzero and use the Clifford anticommutator to see that
ker Gamma(p)=im Gamma(p). Restricting to a nondegenerate 16-dimensional
subspace of the Q pairing then gives Mat_256, so any nonzero module has
dimension at least 256. Both bounds exceed 43.

Consequently the kernel is zero for every nonzero momentum, including
null momentum. The 43 zero-momentum directions do not extend along a
nonzero momentum ray. This does not discard them at the isolated zero
fiber or make a statement about distributions supported at zero momentum.

## Scope and relation to the other first-order target

This excludes the complete gamma-traceless first-order constraint on one
vector parent as a source of ordinary supergravity wave data or independent
middle-level fields. It also excludes any constraint set containing that
entire target. It does not address the gamma-trace 32 target alone; that
requires the separate two-column graviton calculation.

The statement is not an unrestricted vector-parent no-go, a theorem about
constrained gauge quotients, or an irreducibility proof. Higher-order
constraints and nontrivial subquotient constructions remain separate.
