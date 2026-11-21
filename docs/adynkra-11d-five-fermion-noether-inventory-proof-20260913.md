# Finite size of the remaining five-gravitino invariant problem

Let S be the32-dimensional complex Spin(11) spinor and R=V tensor S the
unrestricted352-component gravitino representation. An algebraic
supersymmetry-parameter/five-gravitino scalar coefficient lies in

 (S tensor Lambda^5 R)^Spin(11).

Its dimension is214. This is a character inventory, not a list of214
constructed invariant tensors and not a Noether identity certificate.

The exact GPU calculation builds the exterior characters of R through
j=5 by multiplying all352 distinct factors (1+t exp(weight)). A weight
has spinor coordinates +/-1 in doubled units and one optional vector
coordinate +/-2. Every degree-j weight therefore lies in [-3j,3j]^5
with parity j. The bounded grids retain all possible weights; no
coefficient is dropped by a heuristic cutoff.

The same product is computed in reverse generator order. All1537701
retained coordinates across j=0,...,5 agree, and the same number of
weight-negation comparisons agree. Total dimensions are independently
checked against binomial(352,j), giving

 1,352,61776,7207200,628828200,43766442720.

The raw parameter/five-fermion component count is1400526167040. It is
not necessary to materialize that many coefficients merely to establish
the invariant-space dimension.

To extract the invariant multiplicity, convolve the degree-five character
with the32 spinor weights and use the Weyl alternant at rho-w(rho).
All3840 signed permutations of B5 are included, with doubled
rho=(9,7,5,3,1). Every signed contribution is exported. Their exact sum
is214. Intermediate counts are nonnegative and bounded by binomial(352,5);
even the conservative sum3840*32*binomial(352,5) fits signed64 arithmetic.
No floating-point character arithmetic or modular reconstruction is used.

All four modes pass with identical payload:
5c0ca2b8d4f31c448e7844514034cb433247e84d83ad45c82b65f307960e4aef.
Normal0.203713s,replay0.198379s. The validation runner's inherited unrelated
finite_first_momentum_coaction_inventory_verified flag is not a new coaction
claim and is not used here.

A route to a global five-fermion identity is now precise: construct214
independent invariant polynomials with an exact invertible evaluation
minor, then evaluate the actual covariant residual on that complete test.
Alternatively prove a smaller complete subspace containing the residual,
or perform an exhaustive component replay. The number214 by itself does
not justify inferring a global identity from214 or any number of arbitrary
sampled zero residuals. The current bounded five-fermion pilot remains
only a diagnostic until such completeness is established.
