# Actual constrained-source45 and560 survival

## Exact result

Both the matched45 extraction and its first560 row descendant survive the
EXISTING two-constraint ordinary-scalar construction, in both sign branches.
The45 result is a direct GPU contraction. The560 result follows by an exact
four-swap Clifford identity from that contraction and the previously sealed
row identity r560=r45 Q'_0. No further search is needed.

At physical momentum e10, define the actual constrained source vector

    X=Q'_11 Q'_13 Q'_14 Q'_16 Q'_0 Q'_31 Q'_1 Q'_30 h0.

Every Q' is the FULL operator partial-B'theta with B'=2i B_C. The device gives

    r45(X)=-400/539.

Because h0=U'_plus(T0,e10)=U'_minus(T0,e10) and both source kernels are
Q'-stable, X belongs to each actual common constraint kernel. It is not an
arbitrary ambient theta fixture.

Now B'_(0,j)=0 for j=11,13,14,16. These are entries of the already verified
complementary-index matrix B'. Hence {Q'_0,Q'_j}=-2B'_(0,j)=0 for each tail
charge, with NO omitted translation term. Move Q'_0 left across four charges:

    Q'_11 Q'_13 Q'_14 Q'_16 Q'_0
      =Q'_0 Q'_11 Q'_13 Q'_14 Q'_16.

The sign is plus. The exact sealed row identity therefore gives the explicit
seven-charge constrained-source witness

    r560 [Q'_11 Q'_13 Q'_14 Q'_16 Q'_31 Q'_1 Q'_30 h0]
      =-400/539.

The row includes BOTH theta13 and theta11 pieces with their original relative
coefficient and denominator8279040. This argument uses the full row identity,
not a single-piece equality. Its input is again a Q' word applied to actual
U'_plus/minus data and is therefore in both common kernels.

A second independent seed gives

    r45 [Q'_14 Q'_15 Q'_17 Q'_24 Q'_0 Q'_31 Q'_1 Q'_30 h5]
      =-60/539,
    r560 [Q'_14 Q'_15 Q'_17 Q'_24 Q'_31 Q'_1 Q'_30 h5]
      =-60/539.

Here also all four tail anticommutators with Q'_0 vanish. These are exact
Gaussian-rational values reduced on the device, not modular witnesses.

## What the fixed-family screen did and did not say

The raw producer tested a different560 family:
r560 Q'_i Q'_j Q'_k P0 P1 h with P0=Q'_0 Q'_31, P1=Q'_1 Q'_30.
All26 such tails vanish, with each theta piece separately zero. Those zeros
remain in the payload. They are not evidence of a zero restriction on the
source; the explicit seven-charge witnesses above disprove that inference.
Including P0 after r45 Q'_0 introduces avoidable nilpotent/reordering zeros.

For45,76 of136 h0 tails and126 of208 h5 tails are nonzero. The first two
nonzero tail masks are92160 and16957440, decoded and exported on device as
[11,13,14,16] and[14,15,17,24]. The producer actually applies full Q' tails,
including all contraction and creation paths after the fixed pairs. It does
NOT apply the pure-derivative shortcut from the earlier word-length test.

## Input, normalization, and validation

The contract pins the old global polynomial source constraints and their
Gaussian degree dilation. Both h0 and h5 have T(p,p)=0 at this ray, so their
scalar repair vanishes exactly. h10 is excluded; its theta20 repair cannot
be omitted in a seven/eight-charge calculation.

Complete pair-source scatter/gather checks:2,258,680 entries.
Complete Lambda h0/h5 checks:817,472 zero entries.
Pair-square and Lambda-commutator checks:512 entries, all zero residual.
Maximum paired-source coefficient:17600. Maximum individual contraction
term:1233280. A pre-contraction absolute-sum bound keeps all sums below
4*10^18. All arithmetic is exact integer/Gaussian, not modular or floating.

The deletion controls independently recompute source-oriented sums with a
selected contributing row coordinate removed. They detect26,118,25,196
nonzero changes in the four tested families. There are two piece controls
per560 tail where available. All independent sums and predicted changes agree.

Four-mode payload:

    f2ae13e69721027ca94c1ae53e99d16add1e209d6d79851929066dd5550e2767

Wall seconds: memcheck9.1980, synccheck0.9118, normal0.7735, replay0.7789.
Reports and payloads are byte-identical across modes. The initial preflight
predates witness-export counters and is not part of the sealed validation.

## Scope

The stable Spin(10) constrained source and existing highest-weight row
certificates identify actual45 and560 restricted row channels at the fixed
nonnull momentum. In particular the new ambient extraction is now connected
to a real constructed constrained scalar source.

This is NOT a complete source decomposition, an off-shell supergravity
formulation, a physical gauge quotient, a target SUSY-closure join, or an
irreducibility theorem. It does not prove equality of all singular fibers
with the generated orbit. Additional future constraints may remove these
channels, but the two constraints currently under test do not.

The raw device report retains constrained_source_560_witness=false because
its specifically enumerated560 family was zero. The sealed proof reports
actual560 survival through the exact reordering above, explicitly classified
as an analytic consequence of the direct45 witness and sealed row identity.
No numerical field is overwritten to disguise a negative screen.
