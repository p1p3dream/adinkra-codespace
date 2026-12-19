# Intermediate incidence screens at 1728 (superseded)

[The transverse test](TRANSVERSE-JET.md) eliminates the whole branch.
The row computations here document the narrower route; no accepted
pattern is a realization or an additional independent physical result.

Use the signed row construction of [COUPLED-TOP](COUPLED-TOP.md) and
the mask-20 deletion of [OVERLAP](OVERLAP.md). A side (x,z,m) lists
spinor and 128 masks with G1 through G4 in bits 0..3, spinor G0 in
bit 8, hooks in bits 4..7 of z; m marks same-side shared lines.
On each shared input normalize the spinor map to one and denote
the other map by nonzero λ_j. A single alternating coefficient on
the common line occurs on the two inputs with ratio λ_j; a common
output i similarly scales the second right side by λ_i. On distinct
outputs project onto each summand in turn, setting the other right
side to zero.

* [Coordinate test](sharing.rs), using the binary Clifford frame:
  propagate forced zeros between shared variables. When both systems
  fix a nonzero coefficient the ratio gives a homogeneous linear
  relation. This leaves [396 of 7956](sharing.log) ordered line patterns.
* [Stronger projection](share_control.rs) uses the octonion frame,
  opposite gamma-trace elimination, wedge maps and all output indices.
  Project the spinor affine solution onto each shared input grade
  separately, multiply that projected right side by λ_j, and require
  the other solution to obey these projected equations. Eliminate
  the remaining coefficient variables. Exchange sides and use reciprocal
  ratios. Impose both linear tests on the two factors of the formal
  outer product (λ,1) times (1/λ,1), with equal diagonal entries and
  nonvanishing used coordinates. Dropping the rank-one condition and
  correlations across input grades only weakens the test. This leaves
  [114 patterns](share_control.log), [stored](share_patterns.log) for
  x ≤ y, of which eight ordered patterns avoid mask 20.
* [Binary-frame ratios](shared_ratios.log) on these last sides require
  (-12,-28,21) on grades 2,3,4 for x=15 and (-3,1) on grades 2,3
  for x=262 up to common scale. [Mixed Gram](cross_gram.log) alone
  does not reject them. This is why the transverse derivative, not a
  claim about completing a skew row system, is decisive.

The include shared.inc is the map and elimination prefix from
coupled_skew.rs. All arithmetic used optimized Rust with checked overflow.
