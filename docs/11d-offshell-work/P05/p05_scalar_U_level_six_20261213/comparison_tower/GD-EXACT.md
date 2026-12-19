# G plus D: exact generic kernel and local slice checks

Use the [ordinary mixed-deletion contract](MIXED.md), the [G,D rows](MIXED-LOW.md)
and doubled weights throughout. D denotes the second 4224 row, not the ordinary
outgoing differential. No new wave test is implied by this calculation.

## From upper bounds to equality over characteristic zero

The kernel X on multiplicities has dimension **12,912,594**. The actual
generic kernel in N thus has dimension 846,239,760,384. This is not
the dimension of a physical state space. Of the multiplicity dimension,
660 lies in the [scalar intersection](GD-SCALAR.md), leaving exactly
12,911,934 outside it (dimension of the quotient).

The [integer check](slopes36960/src/bin/gd_kernel.rs) keeps exactly the
eight 36960 difference probes for G and the four second 4224 probes
for D. It uses the simple-string presentation and completeness arguments
of [PLANE36960](PLANE36960.md) and [PLANE4224](PLANE4224.md), not just
a sample of necessary rows. In each position with positive cap, require
the full raw string dimension, lift the columns and check the strings
integrally. Use the ordered two-letter actions, clearing the common
denominator 116121600 as in MIXED-LOW. Fraction-free pivots give a
kernel basis which is substituted on all original rows. Subtract the
incoming boundaries by using the known multiplicity in Y minus row
rank, not raw column nullity. [Log](gd_kernel.log): 78 positions, all
meeting their modular caps. The 79th, (11,3,1,1,1), was already attained
even with an extra row [receipt](last63.log). All zero caps remain
zero by rank. Include the opposite last signs by momentum reversal and
theta rescaling. The [join](gd_join.rs) requires equality with every cap,
sums Weyl dimensions and checks the Freudenthal orbits against them.

If the discarded image is free, the kernel fibre at zero must restrict
to F X plus the restriction of 55 + 32 + 1. Here F is the 65536-dimensional
charge spin module. [Independent character check](gd_dual.rs): multiply
by F using the opposite polarization and shifted Weyl folding, undo
B5 to D5 interlacing in descending lexicographic order and add the Tor
correction once. All 544 resulting types have positive multiplicities,
including 2 trivial and 10 spinor copies. **This necessary character
test does not decide freeness.**

## Transverse rank tests

On the three-space and weights of [HIGH-GD](HIGH-GD.md), the generic
character of ker G per charge simple is (1408 - 55) F + 2 by subtracting
the [Cartan output](G-LOW.md) from Y. The extra 2 F does not reach
first weight above eight. The rank to compare against D on the 1408
input there is therefore the weight multiplicity in

    (1408 - 55) exterior(theta) - F X .

[Prices](gd_prices.log) list 254 weights with first coordinate 9 to 16
and nonempty source, in increasing source size. [Join](gd_join.log)
computes all these ranks. The [second check](gd_dual.log) instead
branches through B4 to D4 and recovers dominant weight multiplicities
by triangular Weyl numerator inversion. It also accounts for the
14 previous height 17 and 18 positions, and two height 19 positions
with rank zero. The last two maps vanish identically in the free target.

[New slice check](gd_slices.rs) uses all bivector times spinor inputs,
the full 4224 descendant bank and the same ordered action as HIGH-GD.
Selecting precisely the drop of two in theta degree gives the origin
matrix, since only two contractions can contribute. For the 63 inputs
of size at most 1600 the two modular ranks in [the log](gd_slices.log)
agree with the characteristic-zero generic rank. Thus an origin minor
survives and the rank there cannot be larger. This gives a unit minor
and a free restricted image in each of these positions. The remaining
191 positions have **only** the character calculation here. No implication
for the full origin module follows. The second character construction
checks the expected ranks, not the individual elimination operations.

Build the kernel bin in slopes36960 using locked offline release Cargo;
run from this directory. Other files use optimized Rust 2021 with
overflow checks. Order: gd_prices, gd_slices 1 1600, gd_join after
both branches, gd_dual. No prior physical or rank runs required.
