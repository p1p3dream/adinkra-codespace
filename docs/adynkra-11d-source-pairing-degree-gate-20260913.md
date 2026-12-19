# Source-pairing degree gate and normalization route

Status: analytic minimal cohomological source-pairing comparison with
explicit trace normalization and published duality premises. A separate
sealer binds these arguments; it is not an automated formal proof checker.
This is not a calculation of the non-minimal regulated measure.
It relies on the finite comparison construction in
adynkra-11d-finite-koszul-comparison-20260913.md.

## A finite degree argument eliminates derivative corrections

For a generator in F_i of internal resolution degree j, every term of
Phi homogeneous of momentum degree r has

    theta degree = i+2r,
    lambda degree = j-i.

To check this, assign each nonzero D block its F-index shift. Constant
blocks lower the index by1. Momentum-linear blocks raise it by1 and the
quadratic bosonic Euler block raises it by3. Thus a D block of momentum
degree r shifts F-index by2r-1. Applying h raises theta degree by1.
The t branch preserves F-index and h t raises theta degree by2 with
momentum degree1. The internal resolution degrees give the second
formula. These statements hold term by term in the finite circuit.

The relevant generator degrees are:

| Sector | F-index | Internal degree | Lambda degree |
| --- | ---: | ---: | ---: |
| outer scalar | 0 | 0 | 0 |
| one-form ghost | 1 | 2 | 1 |
| vector/two-form ghosts | 2 | 4 | 2 |
| spinor ghost | 3 | 5 | 2 |
| graviton/three-form | 3 | 6 | 3 |
| gravitino | 4 | 7 | 3 |
| gravitino antifield | 5 | 9 | 4 |
| graviton/three-form antifields | 6 | 10 | 4 |
| spinor-ghost antifield | 6 | 11 | 5 |
| vector/two-form-ghost antifields | 7 | 12 | 5 |
| one-form-ghost antifield | 8 | 14 | 6 |
| outer scalar antifield | 9 | 16 | 7 |

Use the minimal cohomological source trace of degree lambda^7 theta^9.
For two generators to pair at total momentum degree r, they must satisfy

    (j-i)+(j'-i')=7,  i+i'+2r=9.

Inspection of this complete table shows that the only nonnegative
integer solution is r=0 with the physical dual pairs. The other possible
lambda-complementary cross-pairs have i+i'=8 or10, neither of which
allows an integer r>=0. Therefore the pulled-back pairing has no positive
momentum-degree terms. One need only compute its zero-momentum constants.
This is a stopping argument, not an inference from a few momentum tests.

The trace degree is the standard one used for the scalar source:
Cederwall, section2.1, https://arxiv.org/pdf/1001.0112 . A minimal
cohomological trace is not an evaluation of the non-minimal integration
measure with a chosen regulator.

## Nondegeneracy premise must be justified at the cone vertex

The Koszul homology of a local Gorenstein ring has Poincare duality under
its product (Avramov and Golod, 1971):
https://www.mathnet.ru/eng/mzm9641 .

For the gravitational-spinor ring, do not substitute Gorensteinness of
the projective variety for the needed statement at the affine cone
vertex. A suitable argument uses the actual finite free resolution:
its self-duality, length9 and terminal rank1 identify its dual complex
with the shifted original resolution. Consequently its Ext is
concentrated in degree9 with the expected rank-one canonical module.
Alternatively, its Hilbert polynomial has projective dimension22,
so the affine ring has dimension23; Auslander-Buchsbaum gives depth23
from the length9 minimal resolution over32 polynomial variables, and
terminal Betti number1 gives Cohen-Macaulay type1. These are the usual
local Gorenstein criteria. The resolution and Hilbert data are in
Movshev, AppendixA, Remark54 and Corollary55:
https://arxiv.org/html/1105.0127 .

Once this premise is pinned explicitly, the product trace on Tor is
nondegenerate. The p=0 map Phi identifies E with that Tor space, hence
its pulled-back pairing is nondegenerate there, and by the degree gate
it is a constant nondegenerate pairing at all momenta.

## How to reduce the remaining comparison to one scalar

The hypotheses and finite witnesses used by this argument are spelled
out below and in the appended receipt and suspension convention.

Let Omega be the bound physical BV pairing and Omega' the pairing pulled
back through Phi. If both are cyclic for d, their ratio
Z=Omega^(-1) Omega' commutes with d. The degree gate, ghost numbers and
Lorentz covariance restrict Z to scalars on20 irreducible sectors:

- one sector at each of C0,C1,C6,C7;
- three sectors at each of C2,C5;
- five sectors at each of C3,C4 (trace/traceless graviton, three-form,
  gamma-trace/gamma-traceless vector-spinor).

The gauge arrows force the trace and traceless metric factors equal,
and similarly both vector-spinor factors. The reducibility and nonzero
Euler arrows propagate equality within the three-form, metric and
fermion branches. Constant Qf_BF connects the three branches.
The appended exact nonzero-edge certificate verifies these statements,
so this constant Lorentz-equivariant joint commutant is one-dimensional.

Why Qf_BF may be used needs its own argument. At p=0, the intermediate
complex has the strict odd symmetry partial_theta. The transferred
operator pi partial_theta I is minus the constant linear-lambda part
of D, namely -S q(0): only the theta-linear term of I survives pi.
The augmentation epsilon commutes with partial_theta, so Phi intertwines
these symmetries on cohomology. The top trace is invariant under the
induced partial_theta: a class mapping to theta degree9 would have to
come from H_10, which vanishes. This supplies the needed p=0 invariance
of Omega'. The overall charge sign does not affect a commutant.

The source differential Q is a derivation. A trace vanishing on Koszul
boundaries, followed by spacetime integration with the usual boundary
conditions, makes its quadratic pairing cyclic. This is the intended
justification that Omega' is cyclic for d through Q Phi=Phi d.

If the foregoing gates pass, Omega'=c Omega with c nonzero. Fixing the
trace on the single terminal representative Phi(F9) calibrates c, since
Phi(F0)=1. This is a stated trace convention, not an independently
computed numerical normalization against a preexisting non-minimal
integration measure.

## Boundaries

The appended sections supply the constant-commutant witnesses and physical
suspension signs. The external duality premise and trace convention are
pinned separately. The conclusion is a minimal cohomological pairing
match, not a computation of the non-minimal measure or its regularization.
No claim here of Gates's scalar-U reduction, off-shell irreducibility,
or a new nonlinear interaction.

## Nonzero-edge certificate, 05:13 UTC

component_constant_commutant_connectivity_v1 passed all four modes.
The full input scans cover3552384 bosonic Euler,1362944 fermionic Euler
and2601984 constant supercharge coefficients. The nonzero counts are
3465 for metric Euler,5280 for three-form Euler,31680 for fermionic Euler,
3872 for Qf_BF into the metric and15840 for Qf_BF into the three-form.
These are exact integer input coefficients, not sampled momentum ranks.

The gauge witnesses use p=e_0. They certify nonzero trace and traceless
metric projections, gamma-trace and gamma-traceless vector-spinor
projections, and the exterior s,r,K arrows. Counts are respectively
1,11,32,352 and1,1,1. The gamma-traceless witness uses raised Gamma^0,
including the Lorentzian metric sign. Dual arrows use the bound transpose
identifications. No unrestricted endomorphism space has been computed.

On the20 named irreducible sectors, the resulting19 constraints form a
connected tree. Removing any one produces two components, giving19
independent deletion controls. Some tree edges express equality of
already joined branch scalars through a nonzero Euler or Q block; they
are not claimed to be literal arrows between the displayed branch
representatives. This distinction is necessary for the Schur argument.

All four payloads have SHA256
28c0930c36fa1898a5e57accaf6d314666adffdbd8b4e4cbcb838089d72c3046.
The local validation report SHA256 is
ea843ea23787a9b903f2d8315070bd56c7d701c2e4f4afccc5c60c2bd0588e1b.

## Explicit suspension and trace convention

Write a source element as u times the odd outer scalar basis, so its
physical parity is |u|+1. Define its density pairing by

    Omega_source(Pi u, Pi v) = (-1)^|u| tau(u v).

Here tau has odd parity and selects lambda^7 theta^9. On its nonzero
pairs |u|+|v| is odd, so the displayed pairing is antisymmetric in the
physical coordinates, as in the bound component convention. Cyclicity
follows from tau(Q(u v))=0 after spacetime integration and the graded
Leibniz rule. At zero momentum it similarly holds for the induced
partial_theta action by vanishing H_10.

Normalize tau(Phi(e_F9))=-1. This is well defined because Phi(e_F9) is
a nonzero representative of the one-dimensional top Tor class, while
Phi(e_F0)=1. It makes Omega'(e_F0,e_F9)=-1, the bound component sign.
Under the stated minimal cohomological trace convention, the scalar c
in Omega'=c Omega is therefore1. This is not a numerical integration
of a preexisting non-minimal measure and does not fix a gravitational
coupling constant.

The remaining assembly task is to bind these written arguments and
external duality premises to the verified finite-map benchmark, the
constant-commutant witnesses and the previous full curved-lift certificate.
