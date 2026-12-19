# Literal gravitational count-five detector

The ordinary functional in this package is a rational covector on
**raw evaluated compact Morita singlet cochains**, not on the nominal
eight ordinary coordinates, the 231 bosonic coordinates, or the
Cartan quotient. The support of the row consists of 44 raw
`(radical lambda degree, right active mask, increasing dual radical mask)`
addresses, in counts 8/16/14/5/1 by the lambda degree. The exact rows
in the two v2 receipts agree entry-for-entry, including sign and scale.

## Domain, linear algebra and normalization

* The literal (e_0+e_7+e_{24}+e_{31}) gravitational point and dense
  compact/scaling orbit are bound by the
  [exact gravity orbit proof](../p05_full32_cartan_literal_radical_class-20261203.md).
  `orbit.rs` independently regenerates the 36 compact Lie matrices
  and obtains a unit tangent rank 23, with rank-16 Cartan control.
  The actual gravitational cone is irreducible of dimension 23,
  so this proves density after base change to the field of the compact
  calculation. A homogeneous equivariant cochain is determined by its
  value at the pinned point. This statement does not apply to a lone
  marked tensor component before compact equivariant contraction.
* The (B_4) Weyl alternant with the gravitational resolution
  numerator gives ghost-three dimensions (16,31,21,5) and
  ghost-four (17,38,34,11,2). Only resolution coefficients through
  polynomial degree four are used in this conclusion.
  The first compact group factors in that file are the Morita right
  module; the ungraded marked pricing columns additionally include the
  left compact module and do not define a Morita detector.
* `boundary.rs` builds both evaluated frames by the true stabilizer
  equations and graded root-power bounds. The bounds hold on every
  actual cochain because the acted-on binary spinor root is square
  zero, and a homogeneous polynomial on its unipotent orbit has
  degree at most the number of moved input factors. The modular
  pivots and independent free coordinates certify the upper rank
  needed at each cut. Rational reconstruction uses three primes
  only to propose vectors. A subsequent literal rational check
  verifies all 15 stabilizer equations and all 32 root-power
  constraints in every one of 73+102 distinct normalized columns.
  Density injects the genuine cochains into the constraint space;
  equality with the independent character dimension proves the
  computed spaces are precisely the genuine evaluated cochains.
* The literal null Q uses two right active creators and two
  signed radical dual-wedge creators at this point. The verifier
  applies it to all 73 incoming rational columns and verifies
  the 73 exact second differentials vanish. It independently
  obtains 48 incoming pivots and a 53-column outgoing minor
  with integer Bareiss residue 63515 (mod 65521). Appending
  the closed normalized wave yields an independent 49th class
  direction (augmented minor 1669 mod 65521). Hence the exact
  outgoing rank is both at least 53 and at most 102−49=53.
  The incoming rank is both at least 48 and at most 49−1=48
  because the exact computed covector kills all incoming columns
  and pairs one with the appended class.
* The [normalized source anchors](../p05_117_vertex_count5_bockstein_20261209)
  give exact `first-equation.tsv` and `normal-field0.tsv`, whose
  difference is the actual null boundary of the order-one field.
  Cofactor construction of the dual row gives one on either
  calibration independently and zero on all 73 incoming columns
  over Q. Thus for **every closed singlet**, the result is its
  coefficient on the unique H4 class, independent of representative.
  Genuine ideal boundaries lie in the certified gravitational
  boundary image, so they are annihilated as well. The row is not a
  closure test for a general cochain.

## Pinned use and scope

The compact marked-to-Morita identification is separate. The
[signed Schur contraction](../p05_117_marked_morita_trace_bridge_20261209/bridge.json)
contracts the complete compact source orbit against the left active
44 or 84, before making the scalar compact evaluation. Applying a
single left matrix unit to a lone raw coefficient is not the
required projection. With native input transport for each PBW
descendant, the address-level upper bounds are 44×114=5,016 and
44×176=7,744 before signed cancellation and native Ward expansion.
The surviving kernel should be frozen and combined at source before
building descendant charts, retaining both signed center rails
until the merge. These are not run authorizations, visit bounds,
or claims of exact rank on any marked candidate.

`first-equation-detector-v2.json` and `normal-field0-detector-v2.json`
record the low-level signed rows and both integer-minor controls.
No selected seed, marked source contraction, or physical probe was
opened or run in constructing this package.

The independent `schur-audit.json` checks the 128 PBW vectors
and all 16,384 dual pairings over Q against an antisymmetrized
Clifford reconstruction. The 128 vectors span the entire even
left module and both duals vanish on the complementary odd 128.
The highest left masks 0 and 192 have the unique matching
doubled weights (4,0,0,0) and (2,2,2,0). Their ordinary
comparisons are nonzero by multiplicity one and the archived
TT/form normalization. The exact active 84 orbit additionally
binds its transverse highest wedge to mask 192. The overall
identification of the normalized ordinary component wave with
the Morita generator is needed only for a common signed scale,
not for testing vanishing. The factor 4 in every root is shared
between the exported PBW vectors and the raw descendant operator;
the only further projection factor is the exact trace divisor
44 or 84. Any marked calculation must preserve that same root
factor on the whole cochain.
