# The two-parameter 4224 and 1408 test

In the characteristic-zero ordinary comparison of [MIXED](MIXED.md),
there is no free discarded image for

    (C + tD, U + sV),      C = row4224_0 + 8 row4224_1, D = row4224_1,
                            U = row1408_0, V = row1408_1.

Here s is finite (nonpure), t is finite and nonzero. The argument
also permits adding 24960 and/or pure 10240. Two independent 1408
lines contain a choice with s different from 63. The omitted t
endpoints are covered by [RESONANCE](RESONANCE.md): on the rotation
test's entire grade-18 slice the 1408 target cannot occur (coefficient
grade at most 4 plus exterior grade at most 12). The other pure rows
factor through the same quartic 1144, also of grade at most 4.
The slope convention here is **not** x:y = 1:t for 4224.

## The vertex inequality

Use the [same bank and conventions](C1-SINGLES.md). At each of
166 paired D5 types let X_i be the generic kernel multiplicity after
incoming gauge, m_i the available multiplicity (at most 81). Freeness
splits the map onto its image over the momentum ring, so the retained
kernel M has

    Res M0 = F X + Res(55 + 32 + 1)

as in [PLANE36960](PLANE36960.md). No splitting over the charges
is used. There is an extra necessary condition even without using
the wave gate. For a T-direct summand with free complement the map
Tor_1(M,k) -> Tor_1(N,k) is onto. The first linear symbol is natural:
apply the connecting map for T/m² -> k, with kernel m/m². Thus
all coefficient images of the reference first symbol are in M0.
Under the [ordinary symbol premise](UNIVERSAL.md) they span the
metric, three-form and vector-spinor, namely

    (1+65) + 165 + (32+320).

So for each B5 row h the [price](c1_prices.log) on X must be at
least 1 at 40000, 22200, 31111 respectively, at least -1 at 22000,
and at least zero elsewhere. Digits are doubled orthogonal weights.
In particular the Tor scalar and spinor have already been used once.
This does not infer physical cohomology just from a symbol.

## One polynomial per position

Choose a place at 2147483647 as in [JFINITE](JFINITE.md). Only
finite-dimensional character and generic rank conditions on the
parameters need to specialize. Existence over the complex numbers for
these constructible tests implies existence over the algebraic closure
of the rationals. Normalize the two projective coordinates separately.

A row combination killing C gives a **constant** D constraint since
t is not literally zero. Similarly there are C-only and U-only rows
from killing D and V. The reductions of all these row combinations
lift integrally: clear the desired block on unit pivots of its full
rational rank. Both ranks for C,D are from cd-all-0 through cd-all-3;
for V the [common 1144 cap](C1-PURE.md) suffices at 117 positions,
and [exact V](slopes36960/src/bin/h_v.rs) checks the other 49.
Clearing uses only original rows retained by horizontal elimination.

[Minor builder](h_det.rs) takes independent constant rows, then
completes to m_i pivots at t=814, s=1324 using actual pencil rows.
After eliminating the fixed pivots, the printed column minor has
bidegree bounded by the two selected row counts. It is the reduction
of a regular determinant (up to a unit) on the original columns:
adjoin the fixed pivots and expand by the unit block. Thus a
characteristic-zero kernel of size X_i forces order at least X_i
at the point, by multilinearity. This applies to the two-variable
order, even for nonunit t. It is not a converse. The modular
[table](h_det.log) uses a rectangular interpolation grid plus three
off-grid checks. [Full transpose](h_detcheck.rs) uses the unreduced
block and a new point, agreeing at all 166 positions; flipping the
two slope signs separately changes 147 and 117 results.

## A common divisor before reduction

At s=63 the **simultaneous** kernel of C,D,U+63V has multiplicities
k_i at [31 positions](h_63plan.txt), summing to 33 before dimension
and sign weighting. For 10220 and 11311 the two lower bounds 2,1
already follow from [last63](audit_last63.log), since C factors
through G. For the other 29 the [integer check](slopes36960/src/bin/h_common.rs)
uses the four probes per output of [PLANE4224](PLANE4224.md) and
[MIXED-LOW](MIXED-LOW.md). It constructs the raw null basis and
substitutes every vector in every row. [Modular check](h_plus.rs)
matches these counts. At all positions the s-63 orders of the
determinant polynomials are exactly k_i, including zero elsewhere.

Consequently **before** reducing the lifted determinant one can
divide by (s-63)^k_i. Indeed for every t the fixed kernel is killed
by all selected rows, including the pure constraints. Every minor
of size m_i therefore has that factor over the fraction field,
and monic division preserves integrality. The reduced quotient is
the table with precisely those factors removed. This also works
in homogeneous coordinates. We never replace a nearby slope by
the exceptional slope.

For literal 63 let e_i be the order in t of the reduced quotient
evaluated at 63, including the point at infinity with the original
homogeneous degree. Then k_i <= X_i <= k_i+e_i for the pair alone:
specializing a polynomial after removing the common factor cannot
decrease its vanishing order at the reduced point. The univariate
polynomial here is never identically zero. With extra pure outputs,
each of 24960 and pure 10240 separately kills the common kernel
modulo gauge by the [31 rank gains](h_plus.log). In this case use
**0 <= X_i <= e_i**, not the old lower bound. [Forward](h_literal.rs)
and [reverse](h_litaudit.rs) checks partition t using every repeated
factor layer as in C1-PURE. The latter divides the original tables
directly, checks products up to leading units and tests both sets of
intervals in reverse row order. All [144 strata](h_litaudit.log) fail
in both cases.

## Away from literal 63

X_i positive requires a zero of the **divided** determinant. Over
the residue field extract the two univariate contents, including
infinity orders separately. There are 102 nonconstant mixed parts
g_i(t,s). It is safe to work with possible support only, even after
adding equations.

* For t at infinity use the leading t coefficients, with homogeneous
  s. If all required zeros come from univariate factors, take all
  unions of one support per axis. [Cases](h_piece.rs) include
  generic residues and infinity, with the 63 factor removed.
* Otherwise choose any required mixed zero i at finite t. Choose
  a non-Tor character row negative at i. Some position j priced
  positively there is necessary. For each such j the projected
  coordinate z=t-9973 must be a root of a t factor of j, of the
  resultant in s of g_i with a mixed or s factor of j, or of the
  leading s coefficient of g_i when j has an infinity factor.
  These are necessary, not sufficient. The homogeneous resultant
  includes common roots at infinity.
* [Projection](h_result.rs) constructs 9307 nonzero resultants.
  For bidegrees (a,b),(c,d) the z degree bound is ad+bc. The
  Euclidean evaluations check leading degrees at each interpolation
  point. [Reverse Sylvester](h_resaudit.rs) checks a fresh point
  on every resultant, reversing the arguments and accounting for
  the sign. All 9307 shifted-grid mutations fail.
* [Partner cover](h_project.rs) factors by gcd splitting, not by
  enumerating rational roots. For economy this cover initially
  includes s=63. [Filter](h_divided.rs) removes only the known
  factors g_i(t,63)^k_j of the s-content resultant, by exact
  division, retaining any other possible reason for j. In particular
  a necessary case at a nonliteral slope reducing to 63 is not lost.
  [Reverse check](h_reverse.rs) verifies every negative row and its
  entire positive partner list, checks polynomial cover by division,
  and rebuilds possible supports by nonconstant gcd, using the
  divided factors. It tests the character bounds in reverse order.
  If the maximum of a row on the current box is negative the box is
  impossible; else remove endpoints that cannot reach the bound
  even with all other variables maximizing the row.

Of [4285 blocks](h_divided.log), the two requiring a final check
are the two orderings of positions 1 and 7 (zero-based lexicographic
order), 11111 and 31111. No others can contribute there. The first
has no axis factors; the second has only the removed 63 factor.
The mixed projection has degree 44. [Independent test](h_resaudit.log)
checks coprimality with both leading s coefficients and both
resultants with the s derivative. Thus both divided determinants
have simple s zeros there. A rank loss of two in characteristic
zero would force zero derivative after division and specialization,
so both multiplicities are at most one. But the required 165 and
65 rows give X_1-X_7 >= 1 and -X_1+2X_7 >= 1. Impossible.
[Reverse record](h_reverse.log): 3182 mixed, 992 axes and 111
infinity blocks; all excluded.

## Reproduction

Checked Rust 2021 optimized, locked offline release for the two
slopes36960 binaries. Pass chunk 0 through 3 to h_v, h_common,
h_result and h_project separately (logs h-vN, h-commonN, h-resN
and h-projN). Use the four C1 bank streams in index order for
h_det, h_detcheck and h_plus. Use h_63plan to generate the plan
from h_det, then h_literal and h_litaudit on the common receipts.
Run h_divided, h_resaudit and h_reverse on the projection records.
The raw unfiltered h_screen was diagnostic only. These controls
share input tables, not independent physical measurements.
