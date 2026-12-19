# Six massive types: necessary screens, not constructions

The [five-type exclusion](FIVE-CORNER.md) is the last support
decision used. The six-type search is a separate calculation.

* [Clauses](ten_six_clauses.rs): classify the 26,523,563,913
  six-element subsets of the 166 paired inventory by their greatest
  index. Every unsatisfied sign clause needs a witness from the
  remaining pool. Partition completions by the first available
  witness of the smallest such clause, forbidding earlier choices;
  count the no-witness remainder by binomial coefficients. With no
  outstanding clause use the full pool for the next choice.
  [Both orders](ten_six_clauses.log) account for the total and
  agree on the same 51,505 IDs.
* [Cone](ten_six_rank.rs): same tests as [FIVE-MIXED](FIVE-MIXED.md)
  with six columns, hence four independent common active normals
  on a two-ray face. [Counts](ten_six_rank.log): 24,654 have no
  neighbour; 22,241 fail ordinary inequalities, then 2,513 single
  slope, 665 transfer and 279 conditional. 1,153 remain.
* [Mixed](ten_six_mixed.rs) and [hook](ten_six_hook.rs) use all
  crossing pairs, retaining redundant rays. [441](ten_six_mixed.log)
  then [264](ten_six_hook.log) pass.
* [Face tests](ten_six_faces.rs) use the whole B5 character on each
  ray. [First applicable cut](ten_six_faces.log): 46 singlet
  (FREE-1121), 41 spare, 29 diagonal, 15 two-form, 3 three-form
  (FORM-TOPS), 11 symmetric pair (THREE-FACE), 33 corner
  (FIVE-CORNER). For the spare test, smaller hook or G4 capacity
  can only strengthen the contradiction, by padding the upper
  bounds. For singlet tops their own next contribution two units
  down is vector only, so contributes to none of the G3,G4 or hook
  tests. The corner test requires the entire height-24 table and
  the same height-22 top plus the two symmetric slots. Positive
  multiplicities are required on the full list: whenever a strict
  inequality is used it is weak on every ray and equality rays
  omit a common inventory position. Zero top on an individual
  boundary ray is not evidence of a physical locus.
* [Long spinor test](ten_six_holes.rs) applies [SPIN-HOLES](SPIN-HOLES.md)
  to remove [11 more](ten_six_holes.log). **75 lists remain**
  in this screen. No feasibility or sufficiency is implied. This
  six-type funnel does not have the independent strict elimination
  used for the five-type decision.

This concerns free quotients only, with no change in wave or origin
counts. It is not a classification of general gauge quotients.
