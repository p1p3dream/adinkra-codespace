# P05: The shared core excludes generic lifts at all four pure-outer graph points

Scope: fixed c=0, total and visible rank four, original graphs (1,1), augmented ranks (3,3), nonzero aligned common middle, and two pure-outer probe slices. The [four-point atlas](p05_doublet_carrier_rank4_aligned_outer_two_atlas-20261202.md) fixed the graph points but retained all TN lift freedom. The shared inverse metric now fails on a dense open set in each of those four lift families. Special lift loci are not excluded.

## Retain all lift variables

At each graph point, the adequate six-probe lift for each of the two outer slots and for the pure physical middle row has a common two-dimensional TN freedom. Thus all visible candidates lie in one fixed five-dimensional ambient space A. It is spanned by particular lifts e0,e1,m and by two independent common TN rows t0,t1. Every possible visible four-plane projects onto the three physical directions and meets the TN two-plane in a line.

On the chart where t1 is not in the visible plane, write it as the span of

    e0 + x0 t1,   e1 + x1 t1,   m + x2 t1,   t0 + x3 t1.

This is the full four-parameter lift chart, not a chosen lift. There is a second chart exchanging t0 and t1. Both span the same parameter space of hyperplanes with the required projection. Showing a nonempty algebraic open where the first chart fails is enough for a generic obstruction, not for a universal one.

## A rank-two difference forces common radical tests

Let N_L and N_R be the kernels of the literal augmented mismatch for the two tensors, on the three channel copies of the same visible plane. They have dimension nine. Let K be their intersection. Restrict both cores to K, using the same inverse metric X. The shared term diag(X/4,X/2,X/4) cancels in their difference; the difference is therefore given by the two fixed baseline Grams.

Each restricted core must have rank at most one by the 22-square rank-nine cap. Hence the difference on K must have rank at most two. On a chart where the selected two-minor is nonzero, it has rank exactly two in any feasible case. The two rank-one restrictions then have independent left and right factors. The left and right radicals of their difference are common to both rank-one restrictions. Each such radical row or column, already in K, must annihilate the corresponding entire nine-dimensional restricted core, not just its compression to K: the restriction of that rank-one form to K is nonzero.

This gives joint affine equations in the 16 entries of the *same* X. The test even allows arbitrary complex entries instead of imposing Hermiticity or the signature. If the difference has rank above two, that case is already excluded before these equations are used.

## Exact nonzero witnesses on the lift parameter space

The checker derives the baseline Grams and augmented kernels from the literal returns. It fixes the ambient and kernel pivot charts at a good evaluation of the lift variables and constructs the rational radical equations using the pinned two-minor. Over the split prime 1009, with i mapping to 469, the specializations give:

| Graph factor | Difference two-minor | Augmented 17-minor |
|---|---:|---:|
| Irreducible quadratic, both real embeddings | 313 | 34 |
| Rational graph root -5267/19433 | 112 | 355 |
| Rational graph root 17007/5275 | 960 | 132 |

The quadratic roots are real, so the adjoint fixes the graph coordinate. The checker reduces conjugate lift arrays with the opposite value of i, and uses the same pivot basis. All divisions are by elements nonzero at the specialization. The 17-minors are therefore nonzero rational functions of the characteristic-zero lift variables in each graph fibre. This is a generic exact inconsistency certificate, not a scan-based exclusion. The coefficient rank is always at most 16, while the augmented rank on each certified open is at least 17.

A surviving lift must lie on the union of the exceptional pivot and zero-minor loci. The calculation does not decide those loci, the alternative chart by itself, or any non-pure probe branch. No positivity or one-side metric fit was used.

[Exact checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_pure_outer_core_generic_no.py) · [Pinned rank certificates](p05_doublet_carrier_rank4_pure_outer_core_generic_no-20261202.json).
