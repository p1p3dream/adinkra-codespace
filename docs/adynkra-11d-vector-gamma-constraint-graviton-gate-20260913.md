# Two-column graviton test for a gamma-constrained vector superfield

Status: version 2 passed all four validation modes and was retrieved.
The two-column map has exact rank 2.

## Precisely bounded question

For one ordinary vector-valued superfield, impose Gamma^a D U_a=0 without
a gauge quotient or compensators. At zero momentum and degree 16, the map is

    T: V tensor Exterior^16 S -> S tensor Exterior^15 S,
    T(v tensor s_1 wedge ... wedge s_16)
      = sum_i (-1)^(i-1) Gamma(v)s_i tensor remaining factors.

This is equivariant by the Clifford vector-channel covariance and the
exterior coproduct. The canonical Clifford covariance was checked in the
previous primitive-graviton gate and is bound as an input here.

The published inventory used in the contract gives two copies of the 65
in the domain. Specifically, V tensor 65=11+275+429, while Exterior^16 S
contains one 11, one 275 and no 429. This multiplicity premise is taken
from Gates-Hu-Mak, https://arxiv.org/pdf/2002.08502, section 4.3 and Table 3;
it is not a new character calculation. No target multiplicity assumption
is needed to establish a nonzero minor in the full ambient output space.

## Two highest vectors and completeness of the input span

Column one is V_(+1) tensor u, where u is the existing vector highest
fixture at doubled weight (2,0,0,0,0). The producer regenerates its canonical
numeric-mask weight basis on device and checks all five simple-root
raising maps. A single nonzero-coefficient mutation is required to produce
a nonzero raising residual.

Column two is J(h), where h is the already certified graviton highest
fixture at doubled weight (4,0,0,0,0), and

    J=V_0 tensor rho(G_0)
      +2 sum_i [V_(+i) tensor rho(G_(-i))
                 +V_(-i) tensor rho(G_(+i))].

Here rho is the degree-preserving exterior action. The factor 2 is the
inverse null metric: g_(+i,-j)=delta_ij/2. Consequently J is equivariant,
so J(h) is a highest vector with the required graviton weight.

The producer does not presume that these columns are independent. It
requires a nonzero V_(-1) component of J(h). Column one has no such
component. Combined with the published multiplicity two, this verifies
that the columns span the entire tested graviton highest-weight space.
If this check fails, the run fails rather than asserting completeness.

## Two independent coefficient accumulation routes

The first route scatters each exterior derivative term to a canonical
output row. The second gathers all possible source terms for every output
row, using the transposed gamma lookup and the exterior insertion sign.
Every coefficient of both exported columns must agree between the routes.
All coefficient arithmetic, mask enumeration, sorting, raising maps,
column construction, rank detection and minor evaluation run on device.
Host work is allocation, compilation, file transfer, hashing and reporting.

Gamma matrices are read from the previously certified canonical payload.
The graviton fixture hash is checked against its earlier validation receipt.
The newly used vector fixture is bound and freshly highest-weight checked.
The version-2 reader explicitly decodes the 64-byte statistics header after
the 8-byte magic, rather than relying on an undocumented numeric offset.
It additionally compares all 11264 loaded gamma entries against the
canonical signed partial-permutation formula on device before accepting
any coefficient result. The original failed reader and its outputs are
retained separately; its rank output has no mathematical interpretation.

Each fixture coefficient is signed 16-bit. A source coefficient of J(h)
is bounded by 32*32767, since each matrix is a signed partial permutation
and there are at most 16 exterior replacement terms, with factor at most 2.
The first image coefficient is bounded by 16*32767. The conservative bound
5376*32767 for the second image is below 2^28. All scatter accumulations
therefore fit signed 32-bit arithmetic. Gather uses signed 64-bit sums and
checks equality. The recorded maxima are independently checked against
these bounds. Cross-products defining minors fit signed 64-bit arithmetic.

## Rank certificate and interpretation

Choose the first output row with a nonzero first-column entry. Evaluate
the determinant with every other row on device. A nonzero determinant
proves rank two. If all vanish, they certify the whole column relation,
not merely failure or survival of particular input basis vectors.
The zero-first-column case is handled separately by testing the second.
Both full columns and their ordered output masks are exported for replay.

Rank two would exclude undressed independent degree-16 graviton data in
this particular kernel already at p=0. Rank one or zero would instead
supply a surviving leading candidate space, whose momentum continuation
and remaining fields still need testing.

Neither outcome proves irreducibility, excludes all vector-parent
constructions, or addresses derivative-dressed embeddings, gauge quotients,
compensators, or the other first-order gamma-traceless target channel.

## Recorded result

The complete two-column image has 8,878,048 rows. All independent gather
checks pass, and the new vector fixture passes 2,112,644 raising equations.
The V_(-1) independence test has 91,888 nonzero coefficients. Image columns
have 4,164,272 and 6,870,496 nonzero coefficients, with maximum absolute
values 1,320 and 52,800. The source J(h) maximum is 18,480.

The first two ambient rows give the minor

    [-60, -4920]
    [  0,  -800], determinant 48000.

Thus the full tested graviton highest space has kernel dimension zero.
All four validation modes have identical reports and payload hashes:
0eb91e3e666c3c3d5e57c92d607530b46785abe6d45539a1ac00f95aca96a60c.
The normal executable took approximately 0.294 seconds, including its IO.

Together with the separate analytic proof for the 320 target, neither
nontrivial homogeneous first-order irreducible constraint channel on one
vector parent meets the undressed degree-16 graviton criterion. The 320
target has the stronger zero-nonzero-momentum-kernel result; that stronger
claim is not asserted for the 32 target by this leading-column calculation.
