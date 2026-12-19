# Four-type screen: ten supports remain, not ten solutions

Use the strict ungraded free-deletion assumptions and indexing of
[SUPPORT-FOUR](SUPPORT-FOUR.md). This is a necessary test, not
a classification of modules. The bound of four distinct transverse
types counts diagram pairs once. No type multiplicity is enlarged
or enumerated in the four-type calculation.

## Coverage

Start with 166 columns, the Spin(10) types available in the non-null
multiplicity character of the ordinary incoming module. Enumerate
three ordered choices and intersect all outstanding sign requirements
for the fourth. In particular a negative ordinary coefficient needs
some positive coefficient. A nonzero derivative coefficient on a
parent needs a positive ordinary term there or some opposite signed
term. Apply this also to the fourth choice's requirements. A rule with
fewer allowed witnesses implies one with a superset, so the latter
can be omitted. [Two orders](ten_four_clauses.rs) give the same
[276 lists](ten_four_clauses.log) from 30507895 possibilities.

Use the [eight-column bank](ten_axes.log) and the [remaining 158
columns](ten_spectra.log) from [exterior recursion](ten_spectra.rs).
The [cone calculation](ten_four_rank.rs) checks ordinary dimensions
and signed first moments at all 788 transverse labels against
interlacing and the two Pfaffian tables, one column at a time.

* Impose all ordinary multiplicity inequalities and predecessor tests
  from [SPARSE-SUPPORT](SPARSE-SUPPORT.md).
* On any transverse type u with only one centered slope k, enforce
  the parentwise trace equalities in [MONOCHROME](MONOCHROME.md).
* For each parent R over such a u with P(u) nonzero, its entire
  diagonal block starts with zero constant and derivative k I at u.
  At any branch v of R the derivative on the multiplicity space is
  s I with s = k P(v)/P(u). For each centered slope j different
  from s, a minor of f(tv)-jt I on this block has leading term
  (s-j)^m t^m, with m=m(R). Consequently m is at most the total
  multiplicity on v **outside** slope j. This uses the generic
  Laurent-field rank, not rank of a specialized image.
* Iterate the conditional absent-parent and scalar or vector tests
  of SPARSE-SUPPORT only when their premises hold throughout the
  current cone. Require both positive support and some charge head.

The first calculation intersects a pointed cone with each halfspace.
For a crossing edge the new ray is the positive combination of its
two rays on the new hyperplane. A two-face in four coordinates has
two independent active normals, including any equations of the span.
A coordinate missing on all rays cannot be in the support.

The [independent check](ten_strict4.rs) instead eliminates positive
variables by comparing every upper and lower bound. Strictness is
carried through if either bound is strict. An upper bound for an
eliminated positive variable must itself be strictly positive. To
test if a nonnegative price is forced zero, require it to be strictly
positive and test infeasibility. The checks share character input
but not cone algorithms. [Ray log](ten_four_rank.log) and
[elimination log](ten_strict4.log) agree:

    initially                                 276
    excluded by ordinary conditions           196
    further excluded by one-slope equalities   52
    further excluded by rank transfers         13
    further excluded by conditional tests       5
    still open                                 10

The exact open lists are in both logs. [Small-type data](ten_four_small.log)
gives the vertex inventory on the computed rays; a ray with a zero
coordinate is only a boundary, not a four-type candidate. The
[local two-slope follow-up](ten_chain4.log) did not narrow these
lists. No exclusion relies on that negative search. In particular
nothing here discards a candidate because one chosen lift failed.

These proofs concern a quotient of N satisfying the specified
freeness and symmetry assumptions. They do not preclude other gauge
presentations, show strict closure of a candidate, or decide general
off-shell irreducibility.
