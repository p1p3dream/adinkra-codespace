# 3520: the first nonempty slice actually has constant rank

The isolated 3520 in [ORDER2](ORDER2.md) is still open. On the
three-space of [TOP17160](TOP17160.md), at total first-four grade 17
its image **is a summand**, rank **27904 out of 32768**. An attempted
proof by surjectivity away from zero fails: the Clifford labels on
the six are tied together by the SL(4) projection. They are not six
independently available inputs.
Retraction: the theta count 23 minus 2 misses theta degree 22 only.
It does not say the vertex map is zero on the whole grade-17 slice.
No conclusion about other grades or the full eleven-variable germ follows.

## Which map?

Use the unique projection of spinor tensor Gamma_4 to highest doubled
weight 33311, after D_3 and one additional c. Its highest functional
is computed with monomial (not divided-power) inputs, first label
distinguished, other four sorted. Quotient the 632 weight words by
images of the five simple lowerings from the next weights and by
the 11 vector relations times quadratics in the polynomial factor.
In a semisimple representation this quotient counts highest lines.
The simple lowers replace bit i by i+1 if possible, or remove bit
4 for the last root. The exterior replacement signs are positive;
the parity factor in the last Clifford generator cancels the sign
of removing the last occupied bit up to a common root sign. Apply
the Leibniz rule on all five positions, including repetitions.

[Integer elimination](row3520.rs) gives rank 631; on the two slots
(1;6,31,31,31) and (6;1,31,31,31) it reads 420 and 84, giving the
nonzero second symbol 336 [log](row3520.log). The masks 1 and 6
are respectively of grade -1 and zero. [Second construction](function3520.rs)
uses reverse modular pivots, complement-pair relation coefficients,
rescales to the first normalization and substitutes the resulting
integers into **every** original equation. All 1413 vanish, including
61 ideal columns; the swapped value is again 84. The [functional](function3520.tsv)
has 415 nonzero entries [log](function3520.log). No modular nullity
is used as an upper bound on rational rank.

## Exterior calculation at the origin

The coefficient maximum is 5 and the top is dual 4 times W. Thus at
total grade 17 the output has all ten positive theta letters filled,
no negative letters, and any of the twelve zero letters. The inputs
are the following complete list on the raw cubic cover:

* grade 5 cubic (two grade-2 letters and one grade-1 letter) with
  the same filled factor;
* grade 6 cubic with one grade-1 positive hole or one grade-minus-one
  extra theta letter.

Here the top spinor space has two letters and the next has eight.
Using all cubic monomials is legitimate since the functional kills
the polynomial ideal. A polynomial multiplier in D_3 is inserted
once per **distinct possible** inserted letter, not once per equal
position in the resulting word. The second derivative uses the
distinguished first label.

[Exterior reader](grade17_jet.rs) uses signed exchanges of the four
indices and flips the fifth sign to obtain all eight top rows.
It separates the four torus weights and reduces columns at 65521.
The rank0 column alone in the [output](grade17_jet.log) is used for
the rational lower bound. The mu column is a finite-field first-jet
diagnostic, not an exact minimal generator count. It adds linear
momentum components after quotienting by each copy of the constant
image. The [non-null reader](grade17.rs) includes **both** wedge
terms and their product, retaining the parity-axis direction.
Discarding the quadratic product would not compute this rank.
[Comparison](join3520.rs) of the two tables [gives](join3520.log)
27904 in both, after weighting each of the 19 dominant blocks by
its distinct permutations. The output count sums to 8 times 4096.

## Independent characteristic-zero upper bound

At a non-null parity-axis momentum the twelve zero labels generate
a nondegenerate Clifford algebra. On a 64-dimensional simple take
the six pair masks without bit 4 as contractions, their complements
as creators scaled by the mixed bracket. With the skew signs of
LAST1144 the bracket at label i and its complement is
-2 times (-1) to the popcount of (i AND 10). The regular exterior
module contains 64 copies.

For the grade-6 source, the negative extra letter is removed by
contraction. A positive hole gives the same column space: the paired
negative label fills that hole by wedge with nonzero coefficient,
and anticommutes with the other, zero-grade operator. Thus either
choice gives the same map up to a column sign and nonzero scalar,
and one suffices. For grade 5, nonzero grades in the two derivatives
can contribute only as a positive right label followed by its
negative partner. The opposite order kills the filled factor. The
surviving product is the mixed bracket since the negative label
annihilates that factor. Zero-grade pairs act directly on the simple.

[Compressed calculation](compact3520.rs) uses cyclic mode permutations,
direct cubic lookup and fraction-free integer elimination. It obtains
436 dimensions already on the grade-6 source and no more on the full
3584-column simple block [log](compact3520.log). This is a generic
upper bound on the residual three-space, since rotation and scaling
relate all non-null points there preserving the grading. Consequently
the vertex lower bound meets it. A maximal minor is a unit at zero
and all larger minors vanish identically. Unit cancellation gives
the stated summand, without any surjectivity hypothesis.

To reproduce, build each Rust file with edition 2021, optimization
and overflow checks. The two exterior readers take function3520.tsv
as their sole argument. Other readers take no arguments. The check
of saved digests requires no calculation.
