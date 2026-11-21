# Exact characteristic-zero primitive scalar kernel

## Result

On the complete65536-dimensional minimal Clifford module at the declared
non-null momentum, the primitive scalar PBW operator has exact rank23276
and kernel dimension42260 over the rationals, hence over the complexes.
This statement concerns the finite Clifford module, not the full scalar
superfield's component count or a local off-shell supergravity multiplet.

## Matching lower and upper bounds

Divide the bound integer matrix by its content256, which does not change
its kernel. GPU row reduction in all5817 blocks over the Mersenne prime
2147483647 gives rank23276. This independently agrees with the preceding
rank over65521 and supplies a characteristic-zero rank lower bound.

For every free column in every block, reconstruct the modular null-vector
coefficients as rationals using the Euclidean algorithm. Clear a common
positive denominator within each column. The largest denominator is36;
the largest resulting integer coefficient is102. No coefficient failed
rational reconstruction.

All3140062 coordinates of A N vanish over the integers. On the free-row
coordinates, the exported vectors have a diagonal block with their positive
cleared denominators on the diagonal. Thus the42260 vectors are linearly
independent over the rationals. This gives rank at most65536-42260=23276.
The modular lower bound and integer upper bound coincide, proving exact
rank and completeness of the exported kernel basis.

Rational reconstruction is only a proposal mechanism. Exact multiplication
and the independent free-coordinate block are the load-bearing proof of
the recovered characteristic-zero vectors. No assumption that modular
rank alone equals rational rank is used.

## Integer and validation guards

RREF products are below(2147483647)^2<2^63. Normalization and denominator
bounds are checked before the final integer product. The conservative
product bound222*3960*10^9 fits signed64-bit arithmetic; the observed
kernel coefficients are much smaller. Denominator scaling uses signed
128-bit intermediates and rejects out-of-bound candidates.

Memcheck, synccheck, ordinary execution and replay all pass and agree on
payload SHA256
1c7e251fae6ce585d02e6f256d05f3b0b5434558d5a05ae8f24dc2aa063981c6.
Normal execution0.237 seconds, replay0.238 seconds. The payload exports
all pivot labels, block ranks, cleared column denominators and integer
kernel blocks, with ordering bound by the preceding PBW matrix receipt.

## What this does not establish

The earlier cubic projector ansatz A^3=cA failed. This complete kernel
basis does not turn that failed ansatz into a projector identity.
A basis at non-null momentum is not a proof that the level16 graviton has
a regular polynomial continuation inside the constraint. That requires an
explicit exterior/Clifford convention join and momentum-continuation test.
It does not establish gauge redundancy, the desired physical cohomology,
local irreducibility, or a complete off-shell formulation.
