# Embedded selected symbol: finite rational operator route

This uses the actual selected standalone 117, not a Casimir-isotype
substitution. Let \(A\) be the local ambient ring, \(R=A/(\delta)\),
\(L=(I^4)_0\) the **ambient free coefficient stalk**, and \(Y=D(E)\subset S\).
The goal is a generic rational map \(T\) and a generic-null rational map
\(Z\), both on that same ambient coefficient chart, so that
\[
 S=\ker T,\qquad
 Y=\{s\in L:T s=0,\quad Z(\bar s)=0\}.
\]
These are rational-map specifications, not a computed presentation.

## Data that are actually available

* The [standalone archive](../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md)
  identifies the rational single117 weight vector (128 nonzero
  entries in the ordered 140 gauge-reduced scalar columns), the
  signed equation intertwining, the exact gauge and relative lifts,
  and the actual selected non-null cyclic module. Its carrier
  dimension is \(73,400,320\), halved over the quadratic
  chirality cover. The separate literal-frame archive
  `b8908d7f86949e6bd1b512f4c587a61c886d7f401b5816a0aa67742dca09c53b`
  contains the protected field and equation columns at the fixed
  gravitational orbit chart. Neither archive is a generator matrix
  of the whole embedded \(S\) in ambient polynomial coordinates.
* The signed recombination [seed binding](../p05_117_selected_highest_seed_preflight_20261208.md)
  produces \(D_\eta z\) with 216,712 exact evaluated terms, SHA
  `8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796`.
  These are graded native \((r,u,\mathrm{dual})\) values, not full
  lambda-monomial coefficients. They are the actual equation,
  not a field representative whose gauge would still need to be
  removed. The binding records the nonzero exact pivot with
  \(r=0,u=191\), dual word \([0,1,2,3,4,8,9,10,12,13,15]\), order
  zero, and numerator/denominator
  \(560236344469793728921169155178287625428992/
    458961804539403569549767\).
* The generic native supercharges and ambient stabilizer action
  are documented in the selected-copy source notes and
  [generic transport](../p05_full32_standalone_117_generic_transport-20261205.md).
  Their **literal coefficient action**, rather than a tangent
  formula that drops compact compensators on descendants, is the
  required input to the operator specification below.
* The [normalized matched first equation](../p05_117_vertex_count5_bockstein_20261209/README.md)
  and [44-term count-five detector](../p05_117_raw_count5_detector_20261209/first-equation-detector-v2.json)
  now give exact literal ordinary normalization in the compact
  Morita sector of the gravitational chart. The detector annihilates
  every incoming gravitational boundary in that sector. It is not
  itself a map on a generic arbitrary noninvariant marked component.

## A finite coefficient-mode interpolation gate

The first gap in the generic route is converting the evaluated
**compact Morita singlet** seed to the common full coefficient
module. This is now reducible to literal algebraic interpolation:
[interpolation-chart.json](interpolation-chart.json) gives an ordered
23-direction compact and bidegree-scaling orbit parametrization at
the exact point \(e_0+e_7+e_{24}+e_{31}\), with a verified
integer Jacobian minor \(-64\). Its directions are 20
square-zero compact spin roots, two integral diagonal torus
directions and one independent lambda scaling direction.
By the [gravitational orbit argument](../p05_full32_cartan_literal_radical_class-20261203.md),
the image of their ordered product is dense in the irreducible
23-dimensional gravitational cone. The chart proof checks this
directly, without opening any selected coefficient.

Take \(I+zN\) in each square-zero direction and
\(\operatorname{diag}(t^{h_i})\) in each torus direction, and
apply them to both native 16-label blocks of the point, together
with the indicated scaling. For each quartic bidegree the resulting
map is of degree at most four in each unipotent parameter,
and has absolute Laurent exponents at most eight in each torus
parameter. For example, 5 distinct rational values per unipotent
parameter and 17 distinct nonzero values per torus parameter
give a conservative finite grid, together with 5 nonzero scaling
values. Solve the corresponding linear restriction equations
in the degree-four polynomial coefficient ring modulo the
eleven pure-spinor quadrics. This is intended as an existence
and deterministic reconstruction schedule, not a feasible
dense-grid implementation. Independent rank pivots can select a
much smaller orbit sample set once the quartic coefficient basis
is chosen.

Transport the **value** of the Morita seed on the right-hand
side by the exact compact right Clifford and radical exterior
representation and by its bidegree scaling. This is legal for
the compact singlet seed before restoring the left factor;
one must not use scalar covariance for a single fixed component
of an already noncompact descendant. Density makes the
restriction injective on the gravitational coefficient ring.
Thus the remaining generic gap is not a conjectured new
representation identity: it is the unmaterialized
coefficient-mode interpolation or an equivalent exact orbit
coordinate adapter. In particular the 140 scalar rows are not
that adapter.

## Literal generic annihilator without a huge orbit-column matrix

At the generic pinned momentum, restore a single left active
component to the coefficient-mode seed to obtain \(x=D_\eta z\in L_\eta\).
Choose a rational linear functional \(\ell\) with \(\ell(x)=1\)
by normalizing the above authenticated pivot. Let \(A_0=x\otimes\ell\).
The generic charge algebra is a split \(\operatorname{Mat}_N\)
with \(N=65,536\). Its matrix units are literal products of
signed creation/annihilation operators and the occupation
projectors, using the unit generic charge Gram. Define
\[
 A_1=\frac1N\sum_{a,b}E_{ab}A_0E_{ba}.
\]
This is partial trace onto the charge commutant. It preserves
trace and preserves the condition that the image lies in the
actual cyclic equation subspace \(U=D_\eta(U_\eta)\), because
each charge preserves \(U\).

Then apply the adjoint little-group Casimir singlet projector
to \(A_1\), obtaining \(A_2\). This also preserves
\(\operatorname{Hom}(L_\eta,U)\), the charge commutant and trace:
the little group acts by automorphisms of the charge algebra,
preserves \(U\), and conjugation fixes the trace. A wholly
explicit safe polynomial is
\[
 \Pi=\prod_{n=1}^{9600}(1-4C_{\rm adj}/n).
\]
Indeed a \(D_5\) coordinate weight on
\(\mathrm{Sym}^4 S_{32}\otimes\Lambda^\bullet S_{32}\) is at most
\(2+8=10\) in absolute value: there are sixteen positive
half-weights per coordinate, and an exterior monomial uses
each at most once. The adjoint End space has doubled
coordinates bounded by 40. In the standard root normalization
\(4c=\sum_i \mu_i(\mu_i+2\rho_i^{\rm doubled})\) on doubled
highest weights, with \(\rho^{\rm doubled}=(8,6,4,2,0)\).
All positive eigenvalues are integers at most 9600.
The raw coefficient ideal is a subquotient, so it obeys
the same bound. The Casimir for the stabilizer form is rational
in the pinned norm parameter. The split calculation only
justifies the projector; coefficients descend over that field.

The restriction of \(A_2\) to \(U\) is scalar on each
inequivalent absolutely simple sheet, with mutually conjugate
scalars \(\alpha,\alpha'\). Since \(A_2\) has image in \(U\)
and trace one, neither sheet scalar can vanish: a zero and its
conjugate would both vanish. Put \(m=36,700,160\) and
\[
 u=\operatorname{tr}(A_2)/m,\quad
 v=(u^2-\operatorname{tr}(A_2^2)/m)/2=\alpha\alpha',\qquad
 P_U=(u A_2-A_2^2)/v .
\]
The quadratic identity on \(U\) proves that \(P_U\) fixes \(U\),
and its image lies in \(U\). Thus \(T_\eta=1-P_U\) has
kernel exactly the selected column's cyclic equation space,
not the full 117 isotype. No orbit-column count or
nonvanishing guess at a finite prime enters this proof.

Transport by the signed spin section \(g_p\) on a generic
orbit chart. The projector commutes with the generic stabilizer
and hence \(g_p P_U g_p^{-1}\) is independent of the choice
and descends. Clearing rational denominators in \(T\) does
not change its kernel in the free ambient stalk. It is not
claimed that the projector itself is regular at null or at the
vertex.

## Corrected null readout \(Z\)

At \(k\), use the actual null active Morita factorization of
the polynomial cochains with its signed right active and
dual radical coordinates. For each of the 256 left output
slots, extract its multiplicity cochain, retain raw count
five, and apply **compact invariant projection before lambda
evaluation**. One explicit bounded projector is the polynomial
in the compact \(B_4\) degree-normalized Casimir that is one
at eigenvalue zero and zero at integers \(1,\ldots,1092\).
The coordinate bound is
\(2+5/2+2=13/2\) from lambda degree four, five or fewer
radical holes, and the right active simple respectively;
doubled weights are bounded by 13. With doubled \(B_4\)
rho \((7,5,3,1)\) this gives \(4c\le1092\).
The actual differential preserves the raw count and commutes
with the compact action and with the active Morita extraction
up to the harmless graded sign. Hence invariant projection
annihilates no part of the **ordinary** cohomology coefficient:
its multiplicity is the compact singlet. Now evaluate
each singlet at the complete pinned gravitational point and
pair with the exact 44-term detector. The resulting 256 rows
are defined on ambient raw cochains, even when the input is
not itself invariant.

On actual \(S(k)\) these are precisely the quotient tests
for ordinary \(H^4\), up to a harmless invertible active
coordinate convention. The punctured comparison identifies
\(S(k)/P(k)\) with that ordinary cohomology; \(P(k)\) is
the actual null unit image and not a saturated substitute.
Thus the kernel on \(S(k)\) is \(P(k)\). This argument
avoids printing its 73,400,064 unit columns. On a moving
generic-null chart transport the rows by the inverse spin
section. For descended ambient inputs the test kernel is
independent of the chart, although the target coordinate
rows need not individually be deck invariant. In the quadratic
chart one may keep both coefficients of each row (up to
512 rational rows), which is kernel-equivalent on descended
inputs and avoids a potentially rank-losing naive average.
Clear denominators after this step.

## Remaining execution boundary

These circuits specify \(T,Z\) in a common coefficient model
and give the first explicit interpolation gate needed for
their expansion. They do not materialize a practical dense
ambient matrix. The first unexecuted operation for \(T\)
is the seed coefficient interpolation with a chosen quartic
standard-monomial basis and constant theta/Fock coordinate
adapter, then implementation of the joint commutant projector.
For \(Z\) it is expanding the compact projection/active extraction
in that **same** coefficient basis; the actual gauge image does
not need a separate numerical coordinate export because the
ordinary comparison determines its kernel on \(S(k)\).
Only after obtaining the polynomial rows does syzygy
elimination in the vertex ring compute \(Y\hookrightarrow S\).
There was no origin-kernel, threshold or physical replay.
