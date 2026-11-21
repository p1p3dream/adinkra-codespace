# Exact complex physical frames for a future cubic Ward calculation

Status: coefficient preflight passed all four GPU modes and was retrieved.
This note does not claim a cubic Ward identity or a Pauli coefficient result.

## Momentum and index conventions

Use eta=diag(-1,1,...,1), with contravariant momenta

    p=(-1,1,0,...), q=(0,0,1,i,0,...), r=-p-q.

Their covectors are p=(1,1,0,...), q=(0,0,1,i,0,...),
r=(-1,-1,-1,-i,0,...). All three are null, mutually orthogonal, and
noncollinear. This avoids the vanishing real three-point kinematic locus.

Let n=(1,1,0,...)/2 contravariantly, so p.n=1 and q.n=0.
The vector map N=I+q tensor n_flat-n tensor q_flat is Lorentz orthogonal:
its skew generator squares to zero because q and n are orthogonal null
vectors. It sends p to p+q. On covector components it acts as N_cov.

The spin lift is S=I+(1/2) Gamma(q) Gamma(n). The producer constructs
integer Gaussian matrices 2 N_cov, 4 S and their similarly scaled inverses.
It checks the Lorentz metric, momentum transport, spin inverse, and all
11264 coefficients of the spin/vector Clifford intertwiner independently.
The input physical gamma matrices also receive all123904 Clifford checks.

## Gravitino representatives

The bound null-component fixture supplies 128 independent physical
representatives at p_cov=(1,1,0,...). Apply N_cov to their lower vector
index and S to the spinor index. The result is also valid for r=-(p+q),
since changing the overall momentum sign does not change the homogeneous
Euler kernel. Momentum signs are not discarded in any later vertex.

The producer exports 8 times these transported representatives and checks
all45056 coefficients of the inverse transport. This inherits independence
from the bound original basis without a new numerical rank assumption.
It checks the slash, gamma-trace, longitudinal and chosen null-gauge
conditions. A dropped gamma-trace summand must give nonzero controls.

Those conditions imply the Rarita-Schwinger equation by expansion of
Gamma^(abc) r_b psi_c into slash, trace and divergence terms. The null-gauge
condition intersects psi_a=r_a epsilon only at zero because n.r is nonzero.
Invertible Lorentz transport therefore preserves the complete 128-dimensional
physical quotient. This last completeness argument is analytic and uses
the earlier bound component dimensions.

## Three-form representatives

For leg p use the 84 increasing triples in the span of e2,...,e10.
For leg q use the 84 increasing triples in the span of e0,e1,e4,...,e10.
The respective null duals are n and (e2-i e3)/2. Each transverse space is
nine-dimensional and nondegenerate, hence gives the complete massless
three-form physical space Exterior^3 C^9 of dimension84.

The producer checks an explicit left inverse through the selector Gram
matrix for each basis. It constructs F=p wedge A, verifies the exported
strength coefficients, and checks the Maxwell equation and Bianchi
identity at every required form coordinate. No polarization sampling is
used at this stage.

## Arithmetic and scope

All coefficient arithmetic is on device over Gaussian integers with the
fixed denominators2,4 and8 cleared. Gamma entries and original physical
representatives have magnitude at most1 in each real component. The spin
and vector matrices are sparse sums of identity and signed Clifford
products. The conservative transported-coefficient guard is1024; all
finite contractions in this preflight are far below signed32-bit range.
There are no floating-point tolerances or probabilistic evaluations.

This certifies inputs at one declared complex three-point configuration.
It does not test any interaction. A future complete Ward residual at this
configuration still needs a Lorentz-orbit and degenerate-locus argument
before being promoted to a global on-shell statement. Full local BV cubic
completion and off-shell irreducibility remain separate targets.

## Recorded result

All guard residuals vanish. There are48 nonzero dropped-trace controls.
The largest real or imaginary part of the denominator-8 gravitino
representatives is8. All four modes have payload SHA256
c8824ee114f664a4ef6c3408281321c87d18a50670b8db0be3be81fae6502da3.
The normal executable took approximately0.178 seconds.
