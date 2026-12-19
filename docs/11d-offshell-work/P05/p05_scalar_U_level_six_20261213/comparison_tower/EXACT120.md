# One rational 120 and the two character optima

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Decision and limits

Use the non-point-supported part of [WAVE120](WAVE120.md), including
its rational Lorentz form, rational ordinary 256 wave, minimal positive
rank on the rational norm shell, and the gauge quotient rather than
a chosen cover. Then **m = 1**. The rank is **7,864,320**, with
7,864,064 units and 256 simple factors on the nonzero null normal
trait. Its field passes the saturated test over rational T and is
locally indecomposable at zero for equivariant charge idempotents.
It fails [regular visibility](STRICT-VISIBLE.md).

Neither lower bound 4,290 or 7,007 in [COST120](COST120.md) is
attained. The sharp **separate character-relaxation** bounds are

    field jump d >= 302,852,       invisible dim K >= 1,416,986.

They cannot be simultaneous equalities. They are not measurements
of the actual module. The target invisibility bound is also
1,416,986 for the zero-intrinsic-kernel construction. These are
unit-multiplicity results. They use no point-supported fields.

## B1. Why there is a rational simple with one copy

Choose rational null vectors e,f with 2(e,f)=1. Work over Q(r) at
the rational point p=e+r f of the generic shell p²=r. In the
32-dimensional label space let E be the radical of the bracket
form at f and F the radical at e. Each has dimension 16 and they
are complementary: their intersection lies in the radical at
e+f, which is zero. Consequently at p the form is the orthogonal
sum b_e on E and r b_f on F, with nondegenerate restrictions.
There is no mixed block. This is a choice of label spaces, not
a specialization of the actual lattice at the vertex.

At e and f use the ordinary rational graded null modules of
dimension 256. The active Clifford algebras act by all matrices
since this holds geometrically and dimensions agree. Write the
operators on the second module in parity blocks as

    [ 0  A_s ]        [ 0  r A_s ]
    [ B_s  0 ]   ->   [ B_s    0 ].

This multiplies both diagonal blocks of every anticommutator by
r. On the tensor product take the first operators times identity
and the scaled second operators times first parity, i.e.
1st parity tensor scaled operator. These two sets anticommute.
They give a rational 65536-dimensional simple of the full charge
algebra over Q(r), with no choice of a square root. The geometric
matrix algebra has dimension 65536², so this representation splits
it over the stated field.

For the stabilizer Spin(p-perp), the geometric implementer on that
simple is provided by the exterior model of [the bridge](../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/README.md).
After identifying its charge matrices with the rational ones it
is unique: two implementing actions differ by a scalar character
and the group is connected semisimple. Its Galois transforms
therefore agree, giving a rational action. The left regular
multiplicity is the dual simple. The rational representation
exterior cube of p-perp is geometrically the 120. Its intertwiner
space into the multiplicity has dimension two by base change and
the [census](../../p05_117_transverse_restriction_20261212/regular/scalar_bridge/bridge.log).
Any nonzero rational intertwiner embeds one copy since the
source is geometrically simple. This constructs a rational joint
subspace; parity is preserved by the central spin element.

Transport from p to the homogeneous shell as in WAVE120. No
smaller positive rank is possible in this isotype even geometrically,
by the matrix units and simplicity of 120. Thus **every minimum-rank
choice** has m=1. The null flag is still a subquotient calculation,
not a socle claim. Intersections and modifications leave the generic
fibre unchanged. A local equivariant idempotent on the torsion-free
field extends to the fraction field. Its image is invariant under
the geometric stabilizer there and the charges, hence is zero or
full. The idempotent or its complement then vanishes by torsion
freeness. This also works after completion and extension to its
fraction field by the same geometric simplicity. It is not a claim
about projector maps forgetting covariance.

## B2. Character constraints and exact certificates

Use [CHAR117-REVIEW](CHAR117-REVIEW.md) for the relation image
injection, the Weyl coefficient convention and proof of the inverse.
Use doubled orthogonal labels; a means 10 in compact labels.
Group the two last signs of a D5 type, storing a single multiplicity
and counting both dimensions if the last coordinate is nonzero.
Let R restrict B5 columns to D5 rows by interlacing. All the
D5 characters here are sign invariant. Let H be the geometric
non-null character U times 120, g the relation **image** on a
generic line, k the B5 character of K, a the remaining B5
character of the vertex. The graph argument gives

    R(a+k) = H + g,       0 <= g <= Rk,        a,k >= 0.

Only character constraints are imposed. In particular no existence
of an equivariant relation matrix is assumed for the primal examples
below. The inverse L of R has row y and column x entry the product
of 1 for each coordinate difference x_i-y_i = 0, -1 for difference
2 and 0 otherwise. Set h=LH. The reader recomputes both h and H
from torus weights, not from a guess at a vertex. It uses the
120 sums of three distinct vector weights for exterior cube
(distinct weight slots, with sums counted with multiplicity), and
all 65536 subsets of a chiral 16. The height bound is 10.

**Jump.** We need h+Lg >= 0. For q >= 0 with L-transpose q no
larger than grouped D5 dimensions, dim g >= -q.h. The reader
forms g in descending order, supplying each negative row with
that same column, then obtains q on the used columns by ascending
triangular substitution. Feasibility and equal values are checked
independently of the greedy rule: h+Lg is nonnegative, so take
k=h+Lg, a=0. The two values are 302852. The full nonzero lists
are in the log. No column with first coordinate above 12 can see
those q rows.

**Invisibility.** Equivalently Ra <= H <= R(a+k).
Only B5 columns with restriction supported in H can occur in a.
For nonnegative D5 row prices v,u supported in H impose

    v.Rx <= dim x       for every B5 column x,
    v.Rx <= u.Rx        for each allowed visible column x.

Then dim k >= v.Rk >= v.(H-Ra) >= (v-u).H. The explicit
(a,k,v,u) table in the reader verifies equality at 1416986 with
jump 478740. An exploratory numerical simplex supplied entries;
only the checked integer identities enter the proof. Columns
above the grid either miss the support entirely or have second
coordinate <= c by interlacing, where c is 10 for even labels
and 9 for odd labels. In the latter case lowering the first
coordinate to the same-parity cap c preserves all incident rows
of H, strictly reduces dimension by the Weyl formula, and the
original column cannot be visible (its top row is outside H). This handles
unbounded presentations, including the equality case.

**Incompatible minima.** At the jump optimum only the listed
columns and 44440 can occur. The q-positive rows of h+Lg vanish.
With t the multiplicity of 44440, triangular solution gives
the displayed g plus t times

    [44440] - [44200] - [44220].

In particular 0 <= t <= 2 by the 44200 row, so at least one
44220 is needed. At the visibility optimum k uses only v-tight
columns. None restricts to 44220. This contradicts g <= Rk.

**Transfers.** If the intrinsic kernel is zero, K embeds in K(Y)
by [NONFREE117](NONFREE117.md). For any same-inventory field
with ordinary 583 kernel the price v.Rx on the five ordinary
types is zero except on the 65, where it is 65. Thus even in
that case dim K(Y) >= 1416986 - 65. In the specific point-added
example the target has not changed and retains the full stronger
bound. Its field counts add 583 to both lower bounds because
all scalar rows kill that torsion summand.

## C. Checks and meaning of attainment

[char120_exact.rs](char120_exact.rs) and [final transcript](char120_exact.final)
use exact integer arithmetic. In a fresh output directory:

    rustc --edition 2021 -O -C overflow-checks=on char120_exact.rs -o "$out/check"
    "$out/check" | diff -u char120_exact.final -

The reader checks 81 grouped H types, 61 virtual nonzero h
coefficients, the total rank in both bases, LR on 924 columns,
and both pairs of primal and dual inequalities and their equality
limits. Two overly strong exploratory assertions were rejected:
44440 is also tight for the jump, and 65 carries positive visibility
price. Only char120_exact.final is the final transcript. The
[earlier reader](ten_wave120.log) supplies the distinct transverse
singlet check. No native panel, wave lift or vertex matrix rank
is inferred from these character counts.

WAVE120 is existential: it specifies neither a particular rational
intertwiner line nor the actual flag choices as matrices. Neither
new separate equality is asserted for its lattices. A generic
inventory and punctured wave alone cannot fix the counts: for
example replace the torsion-free field by m_origin^s times itself
and modify the target by Artin-Rees again. Off zero nothing
changes; the vertex generator count is the s-th associated graded
layer, unbounded by Hilbert-Samuel growth in dimension eleven.
Invisibility is at least the jump by the graph lemma. This variation
is not a computation for the original unmodified intersection.
