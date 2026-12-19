# A nonpure 10240 row with a 4224 line

Under [C1-SINGLES](C1-SINGLES.md), no such list has free discarded
image. Additional rows are allowed here. Use 4224 coordinates C+tD
(including D) and 10240 coordinates U+sV with s finite, where V uses
the quartic 1144. These parameters are independent. Use the same
166 paired multiplicity positions, regular highest-space bases and
modular bank; see [J10240](J10240.md) for the eight probes.

## Eliminate the 10240 parameter first

[Diagnostics](h_pre.rs) index 9: the modular rank of U equals the
stacked rank of U,V. Put V first in **horizontal** elimination.
For every position V has exactly its modular rank over characteristic
zero. In 103 cases outside the residual set the cap F times 1144
already gives equality. The [integer reader](slopes36960/src/bin/t_horizontal.rs)
checks the other 42 and all 21 residual cases using the full probe
rows, not only modular pivots (four chunks by sorted plan index mod
four). As in [C1-PURE](C1-PURE.md), highest vectors are lifted and
tested on the string equations before contraction.

Thus a basis of modular combinations killing V lifts over the local
ring at the prime: use a unit minor of exactly its rational rank to
clear the V entries of the other rows. Retaining independent original
horizontal rows in the bank suffices for this implication. These
combinations of U alone must vanish for every finite s, **including
s with a pole at the prime**. At 145 positions their reductions span
the modular U rows. This is an implication for rank bounds, not an
assertion of equality of two specialized kernels.

At the remaining 21 positions use the exact annihilator of the pure
constraints. On it the [tail](slopes36960/src/bin/t_tail.rs) reader
checks that stacked residual rank equals the printed gap d, then
chooses d columns and d U rows with nonzero determinant. Take the
primitive gcd of the corresponding pencil determinant and selected
one-row replacements by the other rows, via exact alternating subset
expansion. Off its zeros, the pencil attains stacked rank and
annihilation forces both U and V to vanish. The [gcds](t_tail.log)
are units, powers of 75+26s, or 15+14s or -15+8s. This step is over
characteristic zero, not a root inference from residues.

## Support check

Use the U anchor [id 18](c1_lines.rs) everywhere except the affected
positions at each of the three literal exceptions. There use the
[replacement](t_ex.rs) U+sV directly (all denominators units).
The [anchor](t_anchor.log) and [three overrides](t_groups.log)
partition the other parameter independently at each s case. Only
upper supports are needed, hence squarefree factors suffice. For
each nonempty support the displayed nonnegative combination of B5
rows avoids 55,32,1 and has strictly negative cost at every surviving
position, checked by interlacing and alternants. The empty case
contradicts the incoming Tor terms. The [guard](t_guard.rs) checks
the 21 tails against the slot plan, the replacement coverage,
selected-polynomial gcds, factor products and price coverage:
280 minors, 664 position tests, 101 groups. These are support
exclusions, so intersections with further rows preserve them.
This is not a statement about all orders or all gauge systems.
