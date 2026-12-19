# Independent forward audit of the degree-12 off-ray join

**PASS mod 65521.** On both inverse curve legs, the raw
theta word 0x00bf48e0 on the positive marked seed with left
b=0 has coefficient 61714 at s=2, curve δ=−3/2, seed
normal +3/2. The rational target values are those in the
producer join.json. This audit checks their residues; it
does not claim a second rational reconstruction.

The Rust implementation reads all 216,712 exact sparse
seed coefficients into the prime field. It applies the
four compact root exponential actions **forward** to the
full seed, separately retaining r and seed-normal order.
Matrices are taken from literal Clifford products. Each
row is carried by the right spin lift and packed exterior
actions; neither output-address stencil nor backward join
is used in this propagation. There are 1,765,068 nonzero
forward coefficients per leg and nilpotence indices 4,4,5,5
on the successive root inputs. The packed exterior action
is forward Λ(g), corresponding to self.ext=transpose(s)
in the archived J.Reader coefficient action. This is a
degree-12 audit, not a replay of the earlier degree-one
work or its separate caller conventions.

Independently enumerate admissible **source** radical masks
by occupancy of the disjoint two-label theta-pullback
blocks. Each uniquely determines the matching raw active
mask. Compute the coefficient of the specified target
from the **forward** raw monomial via a modular 12×12
determinant. Compute the compact vacuum coefficient with
actual theta contraction/wedge operations and signed
radical complement. The resulting 36 native read weights
per leg agree exactly with the reference transposes
reduced mod 65521; they are not inputs to the audit.

Apply the bidegree scale 2^(−r)(−1)^(4−r), compare the full
table of nonzero scaled projections with join.json (64
(r,p,u,m) entries per leg), and sum at seed normal +3/2.
The sign mutation multiplies the active vacuum contribution
by (−1)^popcount(u), giving 48584 on both legs rather than
61714. This tests sign sensitivity without permuting an
exactly commuting pair of roots.

This is one post-pullback raw coefficient. It is not the
compact Reynolds projection, a compressed overlap entry,
or an independent opposite-momentum comparison.

Replay: cargo run --quiet --release --offline --locked --
with, in order, the SQPGATE1 binary, seed, join.json and
the two transpose files listed in SHA256SUMS.
