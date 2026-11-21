# Theta22 Weyl source: complete scalar-unit projection

Frozen next gate after the bounded quartic source passes. No scalar-retention
claim is made by the quartic itself. The following circuit was independently
reviewed before implementation.

## 1. Actual sparse source

Use the full35960 quartic payload from the Weyl-source gate. Its normalization
is j4(W), with denominator4, for p=v1 and h=v2 tensor v2. Define

    x10=(L³/3!) wedge j4(W),
    L=sum_(a=0)^15 c_a r_a wedge a_(15-a),
    c_a=(-1)^popcount(a&5).

This is EXTERIOR multiplication. For each quartic active mask K and radical
triple R with barR disjoint K, there is one term with active mask T=barR union K.
Here bar maps a to15-a and then sorts. There are220 allowed triples per K.
The coefficient in canonical radical-first order is

    (product_R c_a) (-1)^inv(barR,K) j4_K.

Moving r3 past a7 to the sealed active-first PBW interface contributes -1.
This formula follows because the three pair-interleaving swaps and the three
reversals of barR cancel. Replay with literal ten-index exterior sorting.
The known preflight has8 quartic entries, so only1760 raw source terms,
not an ambient theta22 array, are required. Accumulate collisions exactly.

## 2. Complete invariant scalar projection, not sampled coordinates

Use the already sealed N=3 invariant preimage b, with coefficients
(288,-144,-48,8,48,-8) in scalar14 slots(6,7,10,11,12,13).
Use exactly its mixed-variance tensor

    B_i(j,k)=sum U_(i,a) U_(j,b) C_b(a,b,c) J_(c,k),
    U=J^-1 G^-1.

All BFF signs and the two raised legs are those in the sealed source recipe.
Extract every beta_(i,R) for256 first-factor indices and560 radical triples:

    beta_R=(product_R c_a)/256 trace(W'_barR B_i).

The output has143360 exact rational Gaussian entries. The identity N b=3b
already proves that no other radical degrees occur. No full source expansion
is required. Reuse the independent packed/direct Weyl-word replay.

Define an ORDINARY Spin9-invariant bilinear on the reduced Morita space:

    <a tensor X,b tensor Y> = (a^T C_F b) trace(XY)/256.

C_F is the certified symmetric complementary pairing from the right-Q dual
join. Its invariance under quadratic Spin9 generators follows from
C_F g_a=g_a^T C_F. Trace is an invariant bilinear, not an assumed physical
Q-adjoint. It is nondegenerate on each radical Weyl degree. At degree3,

    trace(W'_R W'_T)/256 = delta_(T,barR) product_R c_a.

Verify this full dual mask rule, not just same-mask norms. N3 contains exactly
one Spin9 scalar. Complete reducibility and nondegeneracy imply the invariant
line is nondegenerate, but export and verify its actual normalization

    D_b = sum_R (product_R c_a) beta_R^T C_F beta_barR != 0.

For the candidate source, let X_R be its active Clifford coefficient matrix
in the formal active-first PBW tensor interface. Its complete scalar projection
on EVERY active-right column is

    y_j = [sum_R (product_R c_a) beta_barR^T C_F X_R[:,j]] / D_b.

This is the full invariant projector at N3. Do not add a Pi on the first factor:
the ordinary ungraded matrix realization of radical D is not this formal PBW
coefficient interface. The formula directly inverts the sealed beta_R y^T
source recipe. The only reorder sign is the explicit radical-first to
active-first minus above.

## 3. Acceptance and physical line join

Export all256 y entries and the exact nonzero D_b. Check odd right columns
vanish. Convert back through the genuine right-Q dual join,

    h_out = J C_F y^T.

Require no A84 or psi128 components, and verify proportionality with the
actual physical screen tensor obtained by transporting canonical v2 tensor v2
through the bound gamma/vector frame. Do not silently identify this complex
polarization with the earlier h=e0. Bind the constant p=v1 versus the saved
physical null momentum scale as well. An independently replayed nonzero
proportionality constant is the normalized scalar-retention witness. Its
normalization is relative to the explicit W=(v1 wedge v2) tensor squared
seed and h=v2 tensor v2, not an unbound standard Riemann convention, which
may introduce an additional sign or factor1/2.

Because the leading input degree is exactly N3, the scalar image equals a
constant times the ACTUAL m(s), with content s3 retained. A nonzero constant
is a DVR unit. Do not divide m by s3 or test only its fraction-field span.
For p(s)=v1+s w1 the degree-two Weyl source has terms s^j at
N=3+2j, j=0,1,2. Their scalar coefficients carry s^(2j), so only the
leading N3 term contributes this unit coefficient.

A positive proves that the Lorentz/Q-generated image submodule of this
polynomial field-data source retains physical S after the intrinsic fiber and
invariant projections. It does not assert that the raw entire image lies in S,
that the source is a strict SUSY section, or that a finite global gauge complex
has been constructed. The projected Morita scalar source belongs to C by the separately proved
isotypic annihilation identities. This does NOT assert that the raw Weyl seed
with its other components lies in C. Raw-source C membership is separate.

## 4. Resources and exactness

Scientific arithmetic on GPU only. Compute beta in factored contractions;
143360 output coefficients and at most1760 raw exterior source terms suffice.
Prebound every Gaussian product and reduction before execution. Preserve one
common rational scale across typed sectors, source terms and all256 columns.
Use exact signed128 only if proved i64 bounds require it, never floating fits.
Independent controls: full radial dual mask rule, literal wedge sorting,
packed/direct active words, nonzero scalar norm, wrong source reorder sign,
and independent association of at least one projected nonzero coefficient.
Four numeric modes and immutable input seals are prerequisites to promotion.
