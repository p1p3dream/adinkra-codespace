# Eight exact graviton-54 ray target vectors

At the nonnull reference momentum e in the distinguished 11th vector
axis, the stabilizer is Spin(10). The graviton restricts as 54+10+1.
This certificate constructs a nonzero highest vector of weight 2e1 in
each of the eight previously bound target copies that can receive the 54.
It does not yet normalize their source maps or solve the full lift.

The first eight target seeds from GRAVSEE1 retain their IDs. Short-root
lowering removes their e2 weight and reduces their e1 weight to 2.
Every lowering is replayed by independent scatter and gather operations.
All 20 positive D5 long roots use canonical spin matrices. These matrices
are joined to short-root commutators divided by two, and the four adjacent
minus roots are joined directly to the canonical simple-root action.

On the resulting weight space the D5 quadratic Casimir is
C = 20 + 2 sum_(positive roots alpha) F_alpha E_alpha.
Here F is the transpose of E in the canonical orthonormal exterior basis.
The producer applies factors C-c for the other possible branching values:

- 1144: c = 27,36.
- 935: c = 33,48.
- 7293: c = 27,33,40,48,55.
- 28798: c = 27,36,33,40,49,48,55,64.

These follow from the multiplicity-free B5-to-D5 interlacing labels and
C(mu)=sum_i mu_i(mu_i+2 rho_D,i), rho_D=(4,3,2,1,0). Labels with first
coordinate below 2 cannot contain weight 2e1. The desired 54 has C=20.
More importantly, the final result is not accepted merely by this spectral
argument: every positive long-root residual is checked zero, and each
vector is checked nonzero. Thus every export is an actual D5-highest vector
of weight 2e1 in its original B5 target copy.

The eight IDs have exterior degrees 12,12,8,4,12,8,10,8 respectively.
There are 824,186 independent short-root checks and 4,858,016 positive
long-root checks, all zero. There are 226 changed-coordinate raising terms.
The maximum normalized coefficient over intermediate and final vectors
is 8,533,644, and the maximum pre-normalization coefficient is 345,814,560.
A per-stage coefficient guard stops before continuing after any bound or
zero-projection failure. Each Casimir stage uses at most 20*32*32 terms
per coefficient with input coefficients bounded by 10^9, safely within i64.

Version 1 used an incorrect between-bit sign mask. Its integer highest
residual checks failed; it is retained as a failed diagnostic, not evidence.
Version 2 fixes the mask and adds the independent spin-root commutator
join. All four version-2 stages pass with payload
a24ec8d124579b26f9dce6fb7fe1bd1f356a81f02fb65c1e2d361b418ba8bad9.
Normal/replay wall times are approximately 1.032/1.026 seconds.

A ray target vector is not a full source-to-target intertwiner. The mixed
10 and scalar branches, relative source normalizations, full constraint
residuals, orbit minimization and irreducibility remain unproved here.
