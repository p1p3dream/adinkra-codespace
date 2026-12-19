# Gravitino source descent tensor identification

The next missing component representative is the gravitino, at lambda^3
 theta^4. Its finite descent has two paths: the linear field BF arrow into
bosons, and the quadratic HF arrow into the spinor gauge parameter.
Neither path may be dropped on the ground that it is a gauge direction.

First identify the existing raw HF tensor exactly. Expand the symmetric
lambda pair into ranks 1, 2 and 5, with f, u, z respectively denoting
lambda C Gamma lambda in those ranks. In increasing form coordinates,
use six covariant candidates for a free upper vector index mu:

 f^mu I;
 sum_a eta_a f^a Gamma^(mu a);
 sum_a eta_a u^(mu a) Gamma^a;
 sum_(a<b) eta_a eta_b u^(ab) Gamma^(mu a b);
 sum_(a<b<c<d) eta_a eta_b eta_c eta_d z^(mu a b c d) Gamma^(a b c d);
 sum_(a<b<c<d<e) eta_a eta_b eta_c eta_d eta_e z^(a b c d e) Gamma^(mu a b c d e).

Repeated indices in gamma forms vanish. Gamma matrices without C act on
column spinors. The output acts on psi_mu. The binary HF uses one entry
for each symmetric charge pair, not twice an off-diagonal entry.

Construct all Clifford words and all supported symmetric bilinears on the
GPU. Check symmetry, sparse support and magnitude guards. Compute the
six-candidate Gram matrix with weight 1 on diagonal charge pairs and 2 on
off-diagonal charge pairs. Require its off-diagonal entries to vanish and
its diagonal entries to be nonzero before independently dividing each
projection. Verify the resulting exact rational formula on every one of
528*32*352 entries. Keep a deliberately reversed-sign control.

If the six tensors do not span the saved HF, report the residual. Do not
weaken the test or interpret a failed ansatz as irreducibility. No source
normalization or published higher-theta match follows from this fit alone.
The result supplies a compact input for the full two-path finite descent.
