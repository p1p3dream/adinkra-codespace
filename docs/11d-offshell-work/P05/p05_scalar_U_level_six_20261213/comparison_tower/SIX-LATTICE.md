# Six-type follow-up: 62 lists still need tests

Under [FREE-DELETION](FREE-DELETION.md), continue the 75 lists
from [SIX-SCREEN](SIX-SCREEN.md). Read the [final ledger](ten_six_verify.log)
by zero-based inventory indices, with both conjugates grouped.
These are remaining possibilities under necessary conditions, not
examples of deletions or gauge presentations.

* [Degree refinement](ten_six_degree.rs) extends the long spinor
  test to m >= 11 by [SPIN-SWAP](SPIN-SWAP.md). This alone does
  not remove an entire rational cone [at this step](ten_six_degree.log).
* [Integer scan](ten_six_lattice.rs): bound all six coordinates
  by the first counts in c1_prices.log, justified in [SPARSE-SUPPORT](SPARSE-SUPPORT.md).
  Project the earlier hook rays to each prefix in order of increasing
  caps. Generate necessary linear inequalities by intersecting the
  dual space with the halfspaces of those rays, separating out
  lineality. Every inequality used is also checked directly on every
  ray. Bound the next integer by signed Euclidean division. At full
  points apply the head and conditional cost tests, the spinor
  inequality when applicable, and the absent-parent derivative trace.
  [Log](ten_six_lattice.log): 118117742 bounded tuples before these
  extra tests, 110525405 after, in 67 lists. These are screen counts,
  not exact feasibility numbers. The first tuples are not certificates.
* [Second verifier](ten_six_verify.rs): use the eight empty lists
  only as indices. For the exceptional 27 list, use the cap proof in
  SPIN-SWAP. For the other seven, take all five-row cross products
  from the supplied rays and coordinate axes, retaining either sign
  only if it evaluates nonnegatively on all rays. Scan in the original
  coordinate order using only those inequalities and the incoming
  bounds. Four boxes empty out. For the other three, every integer
  point violates the absent-parent trace: 38 and 971 at 55555, and
  7 at 51111. This does not require completeness of the normals.
  The two scans use the same upstream cone and trace tables.
* [Layer extraction](ten_six_layers.rs) and the second verifier bind
  the spinor cases to the actual virtual character columns. Five
  additional lists violate the new mixed composite inequality.
  An exploratory pass omitted package 7 from the exceptional
  second-spinor formula, failed a coefficient assertion, and is
  not used. The corrected argument handles that list by cap only.

Thus 75 - 8 - 5 = 62. This does not rule out support six, decide
irreducibility modulo gauge or change the all-size lower bound.
The nonzero-null 256 states, 583 ordinary origin cohomology and
329273 matched-image defect count different objects.
