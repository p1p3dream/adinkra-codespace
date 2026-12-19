# Charge-independent lambda Taylor bank for the trace jet

Exact native lambda-only coefficient bank, both normal powers
k=0,1, at the common archived lambda point. This does not apply
theta substitution, active trace, metric pair weights, the choice
y=−εδ, or any opposite rephasing.

## All nine arcs and conventions

Axis order in arcs.tsv, pricing.tsv, and the CLI is 0, (2,−2),
(2,+2), (3,−2), (3,+2), (4,−2), (4,+2), (5,−2), (5,+2).
The nonzero index pairs denote Γj±2Γ(j+5), in the raw
SQPGATE1 normalization. Axis zero is literal Γ0. These are
not individually unit-normalized Euclidean axes. The external
signed sphere metric receipt in SHA256SUMS gives the correct
ordered pair weights; nothing in values.tsv includes them.

Write a literal bidegree (ρ,d−ρ) by tagging it with
independent formal scalars u^ρ v^(d−ρ) before differentiating.
The target lambda arc is q=(r+xAa, a+yAr), with positive
independent x and y. On either aligned axis it is separate
scaling (1+x,1±2y). For each other axis, arcs.tsv gives exact
compact roots R,P and c in raw signed Clifford products:

    Rr=Aa, Pa=−Ar, Ra=Pr=0, RPa=c a, R²=P²=0.
    h=1+cxy; g=(I+xR)(I−yP/h).
    q = g(r+a) with active scale h and radical scale 1.

Thus native equation jets [1,x,y,x²,xy] are
[1,R,−P,R²/2,−RP+c(4−ρ)] in the compensated cochain action.
The Taylor x² coefficient includes 1/2, not the full derivative.
The mixed ordering is RP: in the transposed read, first
pull back R, then P; do not symmetrize it. For aligned axes,
the corresponding factors are
[1,ρ,±2(4−ρ),binom(ρ,2),±2ρ(4−ρ)].
The two individual original controls and the all-axis
seek/check both use only raw gamma inputs, no seed.

Native right spin uses the normalized signed Clifford lift.
The archived J.Reader/C.Read transpose convention gives forward
packed exterior Λ(g), so a transposed native row uses the
transpose radical columns. The synthetic control detects the
wrong R transpose in 168 of 360 test stencils without opening
the physical seed. The signed scaling and conjugate arc
compare on all 32 linear coordinates in controls.rs.

## Pricing and actual read

The support per bidegree and coefficient is in pricing.tsv.
For the raw monomial plan across nine axes plus the shared
constant block, cubic cost is 604 coefficients (20 shared,
54 derivative coefficients on either aligned axis, 68 on
each other axis); quartic cost is 1299 (35 shared, 107 and
150 respectively). These are literal pre-quotient nonzero
coefficient counts, not counts of terminal reads. The alternate
cubic orbit route would require at most 74 bidegree dual
functionals after sharing the two aligned rays, but was not
used for the bank. If starting from the cubic field one
would form w_k = D0(λ) z_k + D1(λ) z_(k−1) and use the
Taylor product rule; each axis has just two x and two y
input coordinates (two radical and two active) with base 4, so fixed-jet D0 terms
have at most four target-address predecessors and D1 at most
two. Summing over all five lambda Taylor coefficients and both
normal orders gives at most 76 predecessor terms per fixed
native output address before duplicate collapse. This is
not a bound on the full theta/active word expansion.

Instead, the executable transposes the exact compact arcs
directly onto the already authenticated strict equation
w. On the one sealed request roster, 20,855 values were
read once, with 8,891 distinct native operands and 4,212
nonzero seed hits. Exactly 14,230 output rows are nonzero;
the first seven columns byte-compare to the request roster.
Input fields are axis,k,r,u,m,kx,ky, tab-delimited; output
echoes them and appends exact numerator and denominator.
Normal index k is the literal archived seed exponent,
with no reparameterization or physical normalization done by
this executable. The earlier degree-12 sign correction was
computed separately by reweighting the archived rational
normal polynomial only; see reweight.log.

Replay the locked offline release binary with gamma, seed,
and the request TSV as the three arguments. The computed
TSV has SHA ae6f83bb395127b7919b32ad591dee7e012247b12bf77684e5c4bc26abcd2d6c.
No independent full first-jet, trace conclusion, or new
off-ray scalar is asserted by this lambda-only receipt.
