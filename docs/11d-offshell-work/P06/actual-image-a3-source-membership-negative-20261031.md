# Undressed three-form source fails the constrained-image membership test

The two saved `00100` embeddings at theta16 give exact Lorentz intertwiners
`J_1,J_2: Lambda^3 V -> U_16`. Their ambient rank-120 images satisfy the
strict old three-form gauge Ward identity and retain the full 120-dimensional
nonnull gauge quotient. That ambient result does not place either source in
`C_sigma = ker M_sigma intersect ker N_old`. The present test evaluates this
missing source-membership condition.

At the unit nonnull reference momentum `p=z`, the old three-form splits under
Spin(10) into a transverse 120 and a gauge 45. The test uses the exact highest
vectors `v1 wedge v2 wedge v3` and `z wedge v1 wedge v2`, respectively. For
each saved copy, the GPU assembles the full PBW source by two independent
methods and applies the complete relevant `M_+`, `M_-`, and `N_old` blocks.
The checked block factors are `A+3960 I` and `A-3960 I` on charge `|q|=8`,
and `B8-960 I` on charge `|q|=3`. The first two are the two branch conditions
for `M_sigma`; the third is the old `N` condition. All residual products use
exact signed integers with a prechecked overflow bound.

The gauge-highest source has zero `M_+` and `M_-` residuals on both copies,
but each has 62,800 nonzero `N_old` cells. One exact `N_old` row is
`(1797120,-449280)` across `(J_1,J_2)`, so its kernel requires
`c_2=4c_1`. The transverse-highest source has zero `N_old` residuals on
both copies, but each has four nonzero cells for either `M` branch. The
first `M_+` row is `(-2396148480,13590720)`, requiring
`c_2=(2292/13)c_1`. The first `M_-` row is
`(-2287422720,-13590720)`, requiring `c_2=-(2188/13)c_1`.

These ratios are incompatible. For either sign, the displayed `N` and `M`
rows form a nonzero exact 2 by 2 minor, `-1052117434368000`. Thus the
common source-membership kernel is zero in the **two-dimensional family of
constant, undressed theta16 embeddings**. Since both operators and source
maps are Spin(10)-equivariant at `p=z`, the two highest-vector tests cover
the full 45 and 120 source summands. The bounded family has no nonzero map
into `C_+` or `C_-` at the reference momentum.

This result does not exclude momentum-dressed corrections, another parent
source, a different constrained construction, or a null-fiber physical
three-form class. It is not a general off-shell obstruction. In particular,
the ambient rank-120 gauge descent cannot be promoted unchanged to a
constrained-image bridge. The next admissible correction search must specify
the complete Lorentz-equivariant derivative-graded source basis before any
further rank test.

The first homogeneous source-lift correction has one momentum factor and
theta degree 18, preserving `theta degree minus twice momentum degree = 16`
in the established scalar-source convention. Its Lorentz source type is
`V tensor Lambda^3 V = Lambda^2 V (55) + Lambda^4 V (330) + hook (1430)`, with
Dynkin labels `01000`, `00010`, and `10100`. The saved theta18 inventory has
no `01000`, two exact `00010` highest seeds, and one exact `10100` highest
seed. Thus the complete degree-one Hom space is three-dimensional for this
scalar-parent source category. The relevant archived seed files are
`level18_00010_highest_weight_kernel_{1,2}.i16le` and
`level18_10100_highest_weight_kernel.i16le`; the saved level18 validation
certifies their raising equations and multiplicities 2 and 1. These seeds do not yet supply
the three tensor-product Clebsch maps or their full PBW source operators.
The next exact screen is to construct those three maps with fixed
normalization, append their `M_sigma` and `N_old` residual columns to the
two theta16 columns, and solve the correctly graded five-column source-membership system for
both signs. Gauge Ward identities for surviving corrected images are a
separate test.
Stop this branch if the resulting gauge- and transverse-highest residual
matrix has trivial kernel or if the surviving kernel maps to zero under
`Fhat120`. A span hit would still require full field-coordinate descent and
generic-null physical retention.

## Reproducibility

The producer is `cuda/p06_a3_source_membership_v1.cu`, using the sealed PBW
and B8 matrices and both bound highest-source payloads. Its four GPU modes
(`normal`, `replay`, `memcheck`, `synccheck`) produced byte-identical reports.
Both sanitizers reported zero errors. The exact file and input hashes are in
`a3-source-membership-v1/seal.json`.
