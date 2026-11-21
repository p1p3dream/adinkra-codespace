# Degree-15 01001 target basis: frozen prerequisite

Use the two saved degree-17 01001 highest fixtures in increasing integer mask
order. The spinor coefficient action is the actual source Chevalley action,
with invariant alternating C_(i,31-i)=(-1)^popcount(i&21). Define
J=T_top exterior^17(C^T), where T_top(e_I)=partial_I Theta_top and derivatives
are written in increasing index order. Since 17*16/2 is even, this has the
literal rule m -> ~bitreverse(m), coefficient product over occupied i of
c_i*(-1)^(31-i). This is a Lorentz intertwiner by invariant C and top volume.
It is an invertible signed permutation, preserves weight, and maps degree17
onto degree15. It is NOT a claim about an ordinary-source Q/Clifford metric.

The producer rebuilds the complete (3,3,1,1,1) weight bases on GPU, verifies
both input fixtures and both transformed outputs against all five complete
raising targets, exports a normalized target basis and a nonzero two-row
minor. Published multiplicity two, independently checked by the existing
inventory code, plus two independent highest vectors proves completeness.
No rational Gram matrix is needed. Each transformed vector is divided by its
integer content and its first coefficient is made positive. The export records
both signed divisors, so the precise relation to the original fixtures remains
recoverable. Full inverse coefficient replay proves the signed permutation.

Inputs have 252162 signed16 entries each. Each output raising row receives at
most32 contributions of magnitude32768, safely within signed64. Normalized
coefficients remain <=32768; the 2 by 2 minor and its products fit signed64
with absolute bound2*32768^2. All scientific arithmetic, content, minor search,
mask enumeration and residuals execute on GPU. Host only orchestrates/exports.
Live main vectors/masks use less than10 MiB, streamed raising targets less
than4 MiB and the canonical half-basis/CUB workspace is guarded below64 MiB.
No ambient2^32 allocation or large highest-weight null solve is permitted.

Controls: increment one selected nonzero source coefficient, then require
at least one nonzero exact raising contribution from that basis monomial.
Independent direct dual sign is recomputed by explicitly reversing/sorting
occupied indices and applying derivative-top signs. Four modes are normal,
memcheck, synccheck and deterministic replay, with unchanged input hashes.
The final 2 by 5 wedge matrix is NOT computed by this prerequisite.
