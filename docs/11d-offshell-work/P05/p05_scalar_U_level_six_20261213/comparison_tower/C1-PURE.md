# One 4224 row and any nonempty set of pure 1144 outputs

Under the ordinary characteristic-zero assumptions of [MIXED](MIXED.md)
and [ORDER2](ORDER2.md), the image of this list is not free at zero.
The pure choices P are 24960, 1408 at 0:1 and 10240 at 0:1, singly
or together. They all factor through **the same projection** of
D3 to the quartic 1144: [ORDER2](ORDER2.md) via the quintic relation,
[ROTATION1408](ROTATION1408.md), [JOINT10240](JOINT10240.md).
We do not assume their kernels equal. This argument does not apply
after adding a row outside the specified set.

Use the raw highest spaces and C+tD convention of [C1-SINGLES](C1-SINGLES.md).
C alone at literal t=0 has the [RESONANCE](RESONANCE.md) integral
direction obstruction. Its grade-18 section is still a solution with
all P: quartic 1144 has first-four grade at most four, exterior
theta at most twelve, and parity momentum grade zero. The rotation
obstruction for C is therefore still necessary. At every other point
we use the character of the hypothetical T-summand at the origin.

## Lower bounds, independent of which pure rows are present

Use one copy of each last-sign pair. At each D5 position let m be
the incoming-gauge-subtracted multiplicity and let a and b be the
multiplicities in F times 1144 and F times 4224. The common intermediate
gives X >= max(0,m-a-b). These are 33 positive bounds summing to 38
without Weyl dimensions. [Reader](c1_prices.rs) uses
Sym²(exterior² V) minus exterior⁴ V and Sym² V for 1144, and
Sym³ S minus (exterior² V) S for 4224. No surjectivity is assumed.
Two additional bounds are essential:

* 60000: m=9, a=5. The pure 1408 row has rank five, hence its
  kernel here is exactly the kernel of the 1144 projection. The
  stack with **both** 4224 rows has rank eight. So even with every
  P present, X >= 1. [Exact check](slopes36960/src/bin/c1_six.rs)
  substitutes 16 independent null vectors on the 24 raw columns,
  all 198 rows. Swapping the 1408 anchor gives rank nine [log](c1_six.log).
* 53111: m=63, b=32. All three P stacked have rank **30**, not
  the available target count 31. The [integer check](slopes36960/src/bin/c1_five.rs)
  substitutes 94 independent raw null vectors on all 2376 rows
  [log](c1_five.log). Thus X >= 63-30-32 = 1.

Both use checked string lifts, reconstructed stencils, and the
triangular free-coordinate null construction. Completeness of the
four 4224 probes is [PLANE4224](PLANE4224.md); 1408 and 10240 use
[MIXED-LOW](MIXED-LOW.md) and [J10240](J10240.md). For 24960, 55111
restricts to (5,j,1,1,±1), j=1,3,5. The lowest first-four sums are
-8,-10,-12. [Weyl check](c1_levi.rs) at two spacings gives 780+240+40
dimensions [log](c1_levi.log). The 1060 independent words with
1054 independent D5 raises plus six probes therefore span over
characteristic zero. This includes the simple raises changing
the first-four sum. As for 10240, induction in weight order then
gives all required probes.

## Upper bounds from any one present row

For each P separately (ids 6,17,19), restrict to its entire modular
kernel in the raw frame as in C1-SINGLES. At rank s of P put k=m-s.
Use an r-minor of the remaining pencil: r=k where available, and
[partial minors](c1_partial.log) in the other 112 tests. If g is the
common divisor of the selected nonzero r-minors, a finite residue z
gives the cap

    X <= k-r + ord_z(g).

Indeed a loss of h ranks in a square minor forces determinant order
at least h by column operations. This is an upper count from the
**modular stack**, not a claim that a characteristic-zero polynomial
has only those roots. Specialize simultaneous rank conditions as in
MIXED-LOW. Infinity is evaluated separately, so no degree assumption
is needed. All positions in a test use the same reduction.

For reduction zero but t nonzero, take also the [horizontal constraints](c1_jet.rs).
The C ranks of the horizontal bank agree at all 166 positions with
[exact C ranks](slopes36960/src/bin/cd_horizontal.rs). Hence every
modular relation annihilating C on those rows lifts locally by a
unit pivot. The resulting (0,d) forces d on the original solution
by division by nonzero t **before** reduction. Stack the reductions
of these d with C and P. Take the minimum of the resulting cap and
the minor cap. This does not divide by zero in the residue field.

## Character contradiction and controls

[Prices](c1_prices.log) use F times X with the last signs paired,
triangular inversion cross-checked by alternating coefficients.
For a B5 row h write its required multiplicity as

    b_h + sum_i a_hi X_i >= 0,

with b_h=1 on 55,32,1 and zero elsewhere. Maximize the expression
on the current integer box. If the maximum M is negative we are
done. Otherwise each variable with nonzero price is within
floor(M/|a_hi|) of its maximizing endpoint. Tighten and repeat.
The bounds apply to every subset containing the chosen P and no
additional inequivalent equations, because both mandatory ranks
used the full set.

[Layered partition](c1_layer.rs), [forward](c1_layer_finish.log),
[reverse audit](c1_layer_audit.log): 151 strata per P, all 453
contradict. The audit recombines 471 selected polynomials into 498
gcds (including unit cases), reconstructs every gcd by factor products,
and repeats the inequalities in reverse order by direct endpoint
testing. Removing the 60000 bound leaves 11 strata per P unresolved
by the reverse test; removing 53111 leaves two. The preliminary
squarefree-only partition was rejected: common support need not
imply common **order**. Only the layered version, splitting every
derivative-gcd layer, is used.

Rust 2021 optimized with overflow checks; locked release slopes36960
for the two integer checks. The cd_horizontal inputs partition the
166 weights by printed line number modulo four. Use the saved four
streams of C1-SINGLES for c1_partial and c1_jet. This excludes a
specific class of free discarded images, not all gauge quotients.
