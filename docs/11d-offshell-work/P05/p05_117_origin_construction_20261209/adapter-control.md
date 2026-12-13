# Literal common coefficient-adapter controls

[adapter-control-v4.json](adapter-control-v4.json) records a
literal source-only check of the
[23-direction interpolation chart](interpolation-chart.json)
and a small independent attachment to the actual archived 117
equation seed. It does not reconstruct the full ambient quartic
seed or expand \(T,Z\).

## Quartic pullback and basis

Using the signed SQPGATE1 antidiagonal spinor bilinear, all
eleven gravitational quadrics vanish on each of the 23
one-parameter curves. They also vanish on both orders of the
first two noncommuting roots and on the successive symbolic
curves based at the 23 successive exact chart points. Six
polarized checks establish that the **whole linear plane**
\(\operatorname{span}(e_{20},e_{24},e_{31})\) is gravitational,
not just the one root curve.

Take the explicit quartic
\[
 q=x_0x_7x_{24}x_{31}+2x_0x_{11}x_{20}x_{31}-3x_0x_7x_{20}^2 .
\]
On the first two chart roots, in the published order, its
restriction is \(1+3ts-3t^2\). Reversing the order gives
\(1+3ts-3t^2-3t^3s\). A direct integer action at \((2,-1)\)
reads \(-17\). A second integer route checks every stage of
the full 23-direction chart and gives \(-168\) for \(q\)
on the recorded parameters. Thus the test fixes ordered
action, ordinary monomial multiplicity and quartic evaluation,
not just tangent rank. The nonzero restriction proves this
control quartic is nonzero modulo the gravitational ideal.

The exact [common quartic reduction](quartic/reduction.tsv)
is used unchanged. The checker inspects all 5,742 rows and
verifies that none contains any of the 15 packed quartic
monomials supported on the three-plane, neither as pivot nor
as tail term. These are actual standard-coordinate directions;
the coefficient of such a monomial is invariant under reduction
and equals its coefficient after restricting to this plane.
Native radical variables are 0 through 15 and active variables
16 through 31, so all three plane coordinates here have \(r=0\).

## Three exact equation-seed coefficients

Use the attached compact Morita singlet, before restoring any
left active factor. The checker verifies that each of the 216,712
archived nonzero labels satisfies all four exact Cartan weights
allowed by its evaluation bidegree on the four supported labels
of the pinned point. This catches a reversal of the right or
dual radical action. It does not by itself prove a fresh
polynomial compact-equivariance theorem; the given scalar
seed and its compact covariance are inherited from the
protected-frame construction.

Let
\[
 a=\frac{560236344469793728921169155178287625428992}
 {458961804539403569549767}.
\]
The anchor output \((\delta\text{-order},r,u,m)=(0,0,191,46879)\)
has doubled compact weight \((-4,2,2,2)\). On the original
two-plane \(\operatorname{span}(e_{24},e_{31})\) the only
admissible quartic is \(x_{24}^3x_{31}\). Its common standard
key is 811807 and its coefficient equals the archived value
\(a\), with no factorial.

For the first chart direction, the exact coefficient-mode
operator on output multiplicity is the sum of the right Clifford
spin lift and the exterior derivation on the increasing dual
mask. Applying its signed transpose to two target coordinates
gives independent controls of those two terms. In both cases
the only nonzero source is the anchor just named. The order-one
coefficients are:

| Target \((\delta\text{-order},r,u,m)\) | Contribution | Coefficient |
|---|---|---:|
| \((0,0,191,46399)\) | Dual exterior transfer \(9\to5\) | \(-a\) |
| \((0,0,47,46879)\) | Right active Clifford spin lift | \(2a\) |

Both targets have doubled weight \((-2,0,2,2)\), so on the
three-plane their only admissible quartic is
\(x_{20}x_{24}^2x_{31}\), standard key 680735. The first root
changes the active input to \(e_{24}+e_{31}+t e_{20}\);
therefore the two derivatives are precisely the coefficients
of that monomial in the corresponding output slots, not
unidentified linear combinations of ambient monomials.

These two derivatives are exact **covariance transports of
archived values**, not new seed evaluations. The reduction
binding promotes them to genuine common-basis entries. It does
not recover outside-plane coefficients, the complete lifted
ambient equation family, or a raw vertex-kernel value. The
independent four-label Segre export is separate.

Reproduce from the adapter-control crate using release
Rust; pass the chart JSON, pinned SQPGATE1 binary, exact
archived seed gzip, and common reduction TSV. Compare the
stdout to adapter-control-v4.json. No physical reads were run.
