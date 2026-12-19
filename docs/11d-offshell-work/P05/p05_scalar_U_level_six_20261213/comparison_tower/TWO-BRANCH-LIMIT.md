# Limit of the first-order two-branch comparison

Start with the [ten necessary cones](FOUR-LISTS.md) after the
[additional inequalities](TWO-BRANCH.md). The fourth displayed
inequality there is redundant on its indicated support.

Instead of either parity alone, allow **any** set of common parents
with no two adjacent by a vector weight. At a fixed ray give each
common parent weight equal to its ordinary multiplicity. A cut is
possible only when their maximum independent weight exceeds the
sum of the two off-slope ranks. This suffices ray by ray: every
particular parent set gives a linear inequality. Intersecting a cone
with one halfspace retains the nonnegative rays and adds combinations
of opposite-sign rays on the boundary. Using every such pair may add
redundant rays, not omit one.

If either slope is absent, the corresponding off-slope rank already
equals the full size of that branch. Otherwise discard a pair at a
ray when either total branch size, or even the weight of **all**
common parents, is no larger than the sum of off-slope ranks.
Only five comparisons need independent-set maximization for the
[like cases](ten_independent4.log). The [solver](ten_independent4.rs)
splits on taking or not taking a vertex and cross-checks small graphs
by subsets. No additional inequality cuts a ray.

There is also a mixed test. If P(u)=0, j nonzero, P(v) nonzero,
compare the two shifted operators at t and t², respectively. Their
constant terms still agree on common parents. The coefficient of t
in the difference on a nonadjacent set is -j times the identity;
the full-rank argument is unchanged. The [mixed check](ten_mixed4.rs)
finds [no unresolved comparison](ten_mixed4.log) even before
independent-set maximization.

This exhausts these particular first-order rank comparisons on the
ten cones, not the charge equations. Interactions along the omitted
vector edges, higher jets, and vertex gauge relations are separate.
