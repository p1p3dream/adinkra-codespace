# Exhaustiveness of the five-value test

For [CARTAN36960](CARTAN36960.md), the 382 dominant weights are
**all** possibilities for a nonzero highest vector, not a sample.
Both readers enumerate every one of the 65536 exterior monomials
of F and all five h. From each F-weight subtract wt(q_h), keep
every dominant result, and deduplicate. Thus every u for which
some u + wt(q_h) occurs in F appears. Since the q_h generate by
positive raises, a highest map zero on all five is zero. The check
248578046 is a dimension reconciliation, not a premise of this
coverage argument.
