# Native producer provenance and exact off-point gate

**A source-side reevaluation route exists without point interpolation
or a new quartic basis solve.** It uses exact action on the genuine cubic
coefficient module and the archived signed transpose lift. The literal
normalization and full theta-frame assembly for the overlap are separate.

## What the original producer really consumes

The original protected-140 tar member direct.py uses seeds() to load
pre-evaluated compact banks (low17, count five/seven, and count-nine
kernel combinations). For each bank it adds the coefficient graph
correction at r+2, applies the signed right volume (except the
already-normalized self case), then evaluates the outgoing differential
as boundary_minor.diff(v,OLD_POINT)+W.normal(v). Both parts use the
fixed lambda point. The metadata says why setting δ=1 recovers the
entire series: each raw count has one prescribed power of δ. Neither
the saved bank nor the resulting equation is a monomial table in lambda.

Consequently replacing OLD_POINT only in diff, or even only in the
terminal point of both differential terms, would apply a new
differential to the **old** input field evaluation. Reusing a source
bank at a new point is not direct reevaluation unless its own
coefficient evaluation is changed. The original source chain is:

    protected 140 direct.py -> exact 140 field and equation banks
    highest bind_seed.py -> exact weighted single117 field z and d_A z
    normalization lift proof -> identifies d_A z with selected w.

No new relative/gauge recipe is necessary for w: the literal eta
correction is d_A-exact and −L+a_l equals δ^(-2)d_A(σ̃+δũ),
so all correction derivatives vanish as cochain identities. The
choice of source is the one in the integral lift, not a fresh
same-residue lift. The archived relative certificate explicitly
binds coefficient-lift and graded differential identities.

## Bounded-native coefficient operation

Use Coefficients() in p05_full32_cartan_pinned_contraction_map.py.
It constructs literal (vector or bivector quadric)×lambda columns
in the archive frame. The archived exact syzygy and trace check
identifies the gamma-traceless cubic ideal coefficient module
of dimension 1408 modulo vector quadrics.

Next use orbit(f) in p05_full32_cartan_pinned_wave_membership.py:
its literal dual seeds are the OLD_POINT evaluations in each
bidegree and weight, and it appends actual compact root words.
Its echelon coordinates represent a full **1408-dimensional
dual orbit**, not a point-sample polynomial fit. Keep this
reference point and orbit unchanged. For each target point ξ
and needed radical lambda degree r form

    ell_(ξ,r)[k] = Σ_{abc} f.columns[k][abc] ξ_a ξ_b ξ_c

on the length-three tags of that bidegree. One can equivalently
use f.polynomial(C.section(f,f.project({k:1}))) as in the
archived actual_h_functionals, since the difference is a vector
quadric relation on a valid spin-transformed pure-spinor point.
Check ξ obeys those vector quadrics and respect the same two
lambda scaling weights. Use bas.read(ell_(ξ,r)) to give the
exact finite root-word expression in the **old** dual basis.
This is just direct polynomial evaluation of the known
coefficient columns, followed by a signed representation
change. It does not interpolate unknown cochain values.

Feed that expression to Reader.ev there (implementation in
p05_full32_cartan_85_joint_poles.py). Its base case reads a
signed (r,u,m) entry of the OLD_POINT bank only in the correct
torus weight, and its recursive cases transpose the actual
right active and radical exterior simple roots. Use a single
bank column, the authenticated single117-field-eta.json.gz,
rather than rebuilding the 140 fields. In that file the
coefficient order is normal power, r, u, word, numerator,
denominator; keep the multiplier prescribed by each address.
Thus this route yields the needed native z(ξ) coefficient
functionals by unmodified archived root signs. To work to
first order over Q(i)[δ]/δ², decompose ell into real and
imaginary parts at each of the two orders and do exact linear
transport componentwise. No floating point fit is needed.

Then apply D_A at ξ, in the same native right frame. To avoid
materializing z or w, pull each requested output (r,u,m) back:

* active j>=16: ξ_j times the j-16 right creation/contraction
  transpose on u, with r and m unchanged;
* radical j∈m: ξ_j times z(r−1,u,m without j), with sign
  (−1)^(position(j,m)+popcount(u));
* normal term j<16, i=15−j not in m: −δ ξ_j h_j times
  z(r−1,u,m with i inserted), with sign
  (−1)^(position(i,m with i)+popcount(u)).

These are exactly the point-open formulas of the original diff
and normal, read as a covector. For the overlap use the separate
fixed-to-curve parameter identification before combining orders;
the calculation above does not make their opposite sign choices
interchangeable. Apply the transported theta covector only after
fixing the full active embedding (or first transpose it to obtain
this bounded list of native rows).

## What is, and is not, closed

This gives a hash-bound constructive route for native off-point
coefficient functionals, with no need to derive a quartic equation
coefficient module: act with D_A on the cubic field instead.
It does not by itself provide the full signed marked left-active
vacuum/right-coordinate embedding E_b0 in the overlap theta chart.
That is the remaining representation operand. The standard active
matrix-unit construction in the archived null reduction gives a
candidate finite exterior oscillator embedding; it must be matched
with the marked gauge frame and opposite normalization, not chosen
again at the target. No off-ray scalar, old rank, or physical row
was evaluated in this audit. Decimal/projected coefficient data are
not substituted for the above signed actions.
