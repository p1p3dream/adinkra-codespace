# A single exterior degree fixes the derivative on every parent

Under the [strict free-deletion hypotheses](FREE-DELETION.md), four
of the five [remaining triples](SPARSE-SUPPORT.md) are impossible at
**all multiplicities**. The only three-type support not excluded here
is 53111,51111,33111, each with its conjugate. This is a necessary
condition, not existence. Larger supports remain open.

## Matrix identity

Write f for the [invariant charge word](SPIN12-GATE.md). Suppose the
Spin(10) multiplicity space of mu in the non-null character F X
occurs only in centered degree e of F, counting every type of X.
Then f(tv) acts there by e t I. This is not just its trace:
the centered number operator is semisimple in the generic fibre.
As in [TEN-GATE](TEN-GATE.md), use a regular frame lifting the
vertex equivariantly. Equality holds over the entire ray by
torsion-freeness. In particular for every Spin(11) parent lambda
branching to mu its diagonal derivative trace must be e m(lambda).

By [Pfaffian inversion](SPARSE-SUPPORT.md) that derivative trace,
for mu with nonzero fifth coordinate, is

    P(mu) [Res^{-1}(T/P)](lambda).

The difference from e m(lambda) is therefore zero separately on
each parent, even when its multiplicity is zero. It is a linear
functional on the allowed columns. Testing the total trace instead
would miss these obstructions.

## Two exact rows suffice

Use the zero-based indices of [the support table](ten_sparse.log).
For mu=44444 the classes 7,1,0,3,27 contribute multiplicities
0,1,0,0,0, all contributions in degree +3. On the parent 44444 the
ordinary multiplicity row is (-1,1,0,0,0), but the difference row is

    (3/7,0,0,0,0).

Thus on these columns the presence of 1 forces 7 to be absent.
This excludes triples (7,1,0), (7,3,1), (27,7,1), and independently
the pair (7,1). The [eleven-slot proof](ELEVEN-SLOT.md) for that pair
does not depend on integral Pfaffian inversion.

For mu=77333 the classes 9,8,7 supply 0,1,0 in degree +2.
On parent 77333 the ordinary row is (-1,1,0), and the difference is

    (4/9,0,0).

Thus (9,8,7) is excluded. These tests do not extend by monotonicity
to untested columns: a new exterior degree can break the premise.

## Checks

[Forward spectral bank](ten_axes.rs) uses the creating half and
signed dominant folds; [spectra](ten_axes.log). [Opposite calculation](ten_mono.rs)
uses all Weyl terms and inverse adjacent differences at shifted
weights, with exterior degree j weighted by 8-j. [Exact rows](ten_mono.log)
give the individual differences and check the ordinary sums. The
differences cancel on summing over the parents, as required. The
first implementation initially detected some failures at the axis
before reaching these two rows. Its [bounded counts](ten_components.log)
are exploratory diagnostics, **not** the basis of the all-size result.
