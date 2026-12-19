# P05: The mixed response branch fails the shared six-probe lift

For fixed c=0, total and visible rank four, original graph ranks (1,1), augmented ranks (3,3), nonzero aligned common middle, and outer projection rank two over its kernel, **neither mixed response pair (1,2) nor (2,1) can satisfy the six chiral-free probes**. The [finite atlas](p05_doublet_carrier_rank4_aligned_outer_two_mixed-20261202.md) supplied four graph points and two TN lines per orientation. This test excludes all 16 cases without choosing a metric or core.

## Same outer and middle transfer for all three rows

For a pinned TN line generator q, both TN middle deviations vanish. The two pure outer responses span a nonzero line h, identical on the two sides because the literal TN maps are exchanged. On the response-rank-two side the graph-zero probe slice projects isomorphically to its response two-plane in the outer columns. On the response-rank-one side its outer projection contains both the response line and h. They are distinct, since the two sides' pinned responses have joined rank three. That projection is also an isomorphism. On each side choose an outer probe frame R with first row h and second row from its own middle-channel response.

The full visible plane projects to the two fixed outer coordinates and one aligned middle coordinate, with kernel the TN line. Choose projected basis rows consisting of the two outer-plane generators and a pure middle row. The last row's middle channel has graph amplitude one and no outer probe entries. Consequently all augmented outer entries, including those of nonzero graph rows, belong to R. Let beta be a representative of the middle response per unit graph, and v the graph-zero middle-probe direction, both from the pinned graph-plus-middle projection. A channel row with graph amplitude alpha and second outer coordinate b must have middle probes

    m = alpha beta + (alpha eta + c b) v.

Here eta and c are common scalars on that side and h has zero middle probe entries. The middle channel's outer coordinates on all three projected basis rows are independent of their TN lifts and invisible entries. Its two middle entries therefore determine the two invisibles by the literal coefficient i/2 times the identity.

Substitute this into the two outer channels and impose only outer containment in R. This is a necessary affine system with 48 equations and 46 variables: 18 TN lift variables shared across the two tensors, four transfer scalars, and 24 outer-plane coefficients. It does not impose the remaining middle equalities on the outer channels.

## Rank mismatch at every algebraic point

The coefficient rank is at most 43 in characteristic zero. For each of the three projected rows, add a multiple of q to its TN lift and adjust its outer-plane coefficients by the TN response. These are three independent homogeneous kernel vectors. The transfer coefficients do not change, since the TN middle deviation is zero. This bound is not inferred from modular rank.

The resultant of the graph quartic and its TN quadratic, eliminating the graph coordinate, is irreducible of degree eight over the Gaussian rationals in each orientation. Thus the eight graph/TN pairs in each orientation form a single characteristic-zero field orbit. The checker finds a nonzero 44-square augmented minor at the good split-prime specialization 1049, with i mapped to 426, the graph coordinate to 16 and the TN coordinate to 770. The selected subdeterminants are 97 and 1023. All divisions in these affine coordinate choices are by elements with nonzero specialization. Hence each minor is nonzero in its characteristic-zero field, and under every embedding. Augmented rank at least 44 contradicts coefficient rank at most 43, excluding all mixed cases.

The both-response-rank-one case was excluded separately by the [unit-minor test](p05_doublet_carrier_rank4_aligned_outer_two_atlas-20261202.md). Thus only response ranks (2,2) remain within this outer-rank-two chart. This is not an exclusion of every original mismatch pair at total rank four.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_aligned_outer_two_mixed_lift_no.py) · [Pinned minors and field receipt](p05_doublet_carrier_rank4_aligned_outer_two_mixed_lift_no-20261202.json).
