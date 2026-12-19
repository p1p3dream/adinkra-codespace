# M5 periods, the ordinary wave and varying charge spectra

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract

A real charge period in a physical sector is different from the
geometric support of polynomial operators on off-shell fields.
This note assumes neither a positive metric nor central eigenstates
on all the auxiliaries. The algebraic claims below require only the
strict algebra, torsion-free fields and the ordinary bracket on an
actual nonzero wave. The countable-period conclusion also uses the
strong generic orbit reduction and a real family on an open set.

## B1. Conventions and ordinary vacuum

[Townsend, (41)-(42)](https://arxiv.org/pdf/hep-th/9612121#page=24)
writes the vector, two- and five-form terms with the constants
included in the tensor charge conventions. The 528 independent
symmetric entries split as 11+55+462. For a flat probe use
[Hackett-Jones, Page and Smith, (47)-(50)](https://arxiv.org/pdf/hep-th/0306267#page=8):
the five-form term carries the orientation sign and 1/5! in a
full antisymmetric index sum. In an ordered-index sum the coefficient
is the signed period of

    dX^M wedge dX^N wedge dX^P wedge dX^Q wedge dX^R

on the spatial five-cycle, suppressing the common tension. Their
[(52)-(54)](https://arxiv.org/pdf/hep-th/0306267#page=9)
include potentials and worldvolume flux; in particular the three-form
worldvolume contribution couples to the two-form bilinear. One
cannot use the flat period alone as a curved-background formula.

On a closed compact spatial cycle with single-valued flat coordinates
the integrand is exact. A static brane in its timelike rest frame
has no time-index period on a constant-time slice: it gives B, not
the longitudinal p-flat wedge A of [M5-FLATS](M5-FLATS.md). A
single planar density is simple. Its nonzero oriented five-plane
has orthogonal stabilizer SO(5) x SO(5) on the spatial ten, up to
covering. Each odd-dimensional block has a torus-fixed axis. Adding
other charges can only shrink the stabilizer and cannot cure that
failure of DIRAC-WALL (for closed spectra, use conjugacy into the
compact group). More generally nilpotent complex simple blades are
not the rest-frame real planar example.

## B2. A nonplanar real example passing the torus filter

On five orthogonal spatial two-planes put
z_j = dx_(2j-1) + i dx_(2j), J_j = dx_(2j-1) wedge dx_(2j).
Products of forms below denote exterior products. Consider

    B = Re(z_1 z_2 z_3) (J_4+2 J_5).

This is a sum of eight integral coordinate blade periods. In units
of unit periods and tension it can be produced kinematically by a
collection of oriented five-tori wrapped on a spatial ten-torus
with the indicated multiplicities. The diagonal torus theta_1+
theta_2+theta_3=0 with two spectator angles preserves it and has
no fixed ten-vector. In fact the normalized contraction Gram matrix
has eigenvalues 10 (six), 4 (two) and 16 (two). Thus the connected
stabilizer preserves the three blocks; the six-block preserves
Re(z_1 z_2 z_3). Its connected orthogonal stabilizer is SU(3):
in the complexified splitting into two dual three-spaces the two
skew off-diagonal blocks act injectively on the opposite volumes
in distinct mixed slots, and the trace must vanish. Hence the
connected stabilizer has dimension 8+1+1=10. It is **not** the
torus-only case of M5-POLES.

As a sign and scale check, in the rest normalization of M2-SPECTRUM
each ordered spatial term contributes a symmetric involution
Gamma_0 Gamma_I: five spatial gammas and one time gamma give square
+1. The operator norm of the sum is at most the absolute coefficient
sum 12, so mass at least 12 suffices for algebraic positivity with
no other charges. This is not a mass prediction, a supersymmetric
bound-state existence claim or a vacuum construction.

## B3. The ordinary wave is a further obstruction

For any actual ordinary 256 wave on which the specified charges
act with the ordinary translation bracket, linear independence of
the 528 channels makes every tensor component zero on the wave.
In particular if I is any polynomial central relation of the generic
family, after clearing denominators it holds on the entire lattice
by torsion-freeness. At every punctured null momentum e one must have

    I(e,0,0) = 0

by applying it to a nonzero wave vector. Equivalently the ordinary
zero-charge null locus belongs to the central closure, not just to
a space obtained by multiplying equations by r. Failure rules out
the wave even before testing its first normal. This is independent
of a regular row at the vertex. In particular a finite list of
nonzero fixed five-form norms is impossible by taking the product
of their linear factors. The example of B2 at fixed scale fails:
its squared spatial norm is 20 in the ordered convention.

Even a countable fixed menu of nonzero spatial squared norms cannot
supply a charge point for every timelike norm in an open interval
on the same rationally simple family. Indeed the invariant squared
norm has an irreducible minimal polynomial over Q(r): on the generic
norm shell it is constant on each closed geometric orbit and the
values are conjugate. Clear denominators. Each fixed value solves
the polynomial at finitely many r unless it is a constant root
identically. Such a root is algebraic over Q by taking one nonzero
coefficient in r; its rational minimal polynomial must then divide
every coefficient. By irreducibility over Q(r) the relation reduces
to that constant polynomial. It does not vanish at zero unless the
root is zero. This contradicts the wave. Here "supply" means joint
spectral points of the central closure, not additional sectors
unrelated to the off-shell family. No argument quantizes the norm
of a general mixed-signature tensor or a continuous density.

Thus a nonzero fixed M5 period selects additional charged or
topological sector data; it is not the ordinary Lorentz-invariant
vacuum. Spontaneous breaking of the vacuum does not follow from
the existence of charged states. Likewise a covariant orbit of
internal operators with a norm varying with momentum and vanishing
on the wave does not by itself require a non-ordinary vacuum. No
physical realization of such a strong tower follows from period
arithmetic.

## C. Controls

[ten_m5period.rs](ten_m5period.rs) expands the eight terms, checks
all entries of the contraction matrix, blade overlap parities and
the absolute coefficient sum. [Log](ten_m5period.log). It also
checks the radical dimensions, compact intersection bounds and
even-sign spans used in M5-VERTEX. No background or wave solver
is involved.
