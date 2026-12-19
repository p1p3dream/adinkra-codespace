# The quadratic PBW degree-30 strict flat target

The [exact continuation](physical-fk-frozen-flat30-quadratic-complete-exact-20261120.md)
now proves that all 31,461 classified quadratic directions lift in
characteristic zero. The partial results below describe the
earlier cutoffs.

On the full polynomial null shell the pure PBW degree-30 strict
flat three-form target vanishes in momentum degrees zero and one.
Its quadratic dimension is **31,461**. It splits as the scalar and
two multiplicity-one irreducibles with doubled highest weights
$(4,4,4,0,0)$ and $(4,4,4,2,0)$, of dimensions 7,865 and 23,595.
The scalar has a complete frozen lift.

## Reduction to two spinor slots

At pure PBW degree 30 the active contraction argument from the
[degree-31 calculation](physical-fk-frozen-flat31-quadratic-target-20261119.md#why-the-longitudinal-component-vanishes)
gives zero longitudinal contraction. The polynomial Koszul identity
then writes the potential as $EI B$, with $E=p\wedge$ and $I=\iota_p$.
Thus nothing exists in momentum degree below two, and at degree two
the donor is constant in $\Lambda^3 V\otimes\Lambda^2 S$, of dimension
81,840. The pairing and invariant spin volume identify PBW degree 30
with an alternating pair of spinor slots. The map $EI$ on the
constant three-form is injective, exactly as at degree 31.

When the radical derivative wedges with the PBW coefficient,
volume duality identifies it with contraction against one of
the two alternating slots. The active derivative component
is killed by the projected trace in the null flatness equation.
Thus the same polynomial residual $\Gamma(p)T EI$ as in
degree 31 acts on one slot with the other as a spectator.
The target corresponds to the intersection of
$\Lambda^3 V\otimes\Lambda^2 S$ and
$(V_{32}\oplus V_{3520})\otimes S$ inside
$\Lambda^3 V\otimes S\otimes S$.

The same argument gives a general quadratic target reduction.
For pure PBW degree $g=32-k$, with $1\le k\le32$ and $g\ne16$,
embed $\Lambda^k S$ in $S\otimes\Lambda^{k-1}S$ by alternating
contraction. The quadratic target is the intersection of
$\Lambda^3 V\otimes\Lambda^k S$ with
$(V_{32}\oplus V_{3520})\otimes\Lambda^{k-1}S$ in that ambient
space. A constant projected trace computes this intersection.
This does not characterize the frozen image in those degrees.

## Exact calculation

In $\Lambda^3 V\otimes S$, Clifford trace $T$ is nonzero
on $32,320,1408$ and zero on $3520$. On the receiving
$\Lambda^2 V\otimes S$, let $J$ be the Clifford two-form
injection of the spinor. The actual Cartan matrices verify
$T^2 J=cI$ at a nonzero integer scale. Thus the slot condition
is the kernel of the constant projected trace $(cI-JT^2)T$.
No polynomial momentum matrix is needed for this rank calculation.

The doubled Cartan character yields 17 independent highest-weight
blocks whose multiplicities account for all 81,840 donor dimensions.
The simple-root equations recover a complete exact highest basis
in each block. Projected-trace ranks leave the three irreducibles
above. Every surviving highest vector was also substituted, slot
by slot, into the original cubic Clifford residual modulo the
null quadric.

## Frozen image so far

Two degree-one frame covariants lift the scalar. The exact replay
has zero residual in all **27,624 rows**: 12,960 literal three-form
rows and 14,664 metric quotient rows. The source basis includes
six inputs through momentum degree two, but the witness uses
neither the scalar source nor the degree-two frame.

The tests through PBW degree 28 for the 7,865 and 23,595 use 76
and 128 covariants respectively. The exact reconstructed witnesses
pass **1,747 and 1,198 rows**. With these same source inputs, the
first incompatible band modulo 257 is PBW degree 26 for both.
That is a statement about the cutoff in one field, not a
characteristic-zero obstruction. Frame PBW 25 and PBW 23,
corresponding to source momentum degrees three and four, can
contribute to the literal degree-26 band.

For the 23,595, the [degree-three continuation](physical-fk-frozen-flat30-degree3-field-basis-20261120.md)
extracts all 411 frame and four scale basis vectors modulo 257
and 269, and verifies each basis against the original root rows.
The enlarged source has a normalized witness through all 255,127
literal anchor rows in both fields. Characteristic-zero
reconstruction and verification are still required.

For the 7,865, the [separate degree-three continuation](physical-fk-frozen-flat30-7865-degree3-field-20261120.md)
adds all 216 frame and two scale covariants. Its normalized witnesses
pass all 333,554 literal rows modulo 257 and modulo 269. This also
requires characteristic-zero reconstruction and verification.

This does not cover arbitrary higher momentum generators, mixed
PBW degrees, or independent off-shell gauge data.

[Target classification and literal image receipts](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat30-quadratic-target-20261119/).
