# Grade-18 regular four-form source rank

The complete homogeneous grade-18 strict regular-G4 source family has eight Lorentz-equivariant channels:

| Momentum degree | Theta level | Channels |
|---:|---:|---|
| 1 | 20 | 00100 |
| 2 | 22 | 00010 |
| 3 | 24 | 00100, 20100 |
| 4 | 26 | 00010, 20010 |
| 5 | 28 | 00100 |
| 6 | 30 | 00010 |

The six 00100/00010 columns are exact typed Lefschetz lifts of the three-form and four-form curvature sources. The two hook channels use the polynomially regular factorization `T=U∘i_p`: the 20100 field map is in `H²V⊗Λ³V`, and the 20010 field map is in `H³V⊗Λ³V`. Their physical longitudinal Clebsch pairings are 9 and 21, respectively, so both source lines are nonzero. An earlier 20010 test in `Sym²V⊗Λ⁴V` was incorrectly typed and was rejected; it did not establish regular descent.

At `p=z`, the Spin10 longitudinal three-form is irreducible of dimension 120. All eight columns were streamed through the exact source constraints `M_σ,N_old` and curvature image `Fhat` on the full 1,639,960-cell operator block. Both branches have source-constraint rank 3 and kernel dimension 5. The curvature map has rank 3 on that five-dimensional constrained kernel. A nonzero three-image minor is `2980395207015316586496000`. Four GPU modes were byte-identical, sanitizer errors were zero, and a one-coefficient mutation changed each column's output. The hook columns retain free nonzero Hom scales; the ranks and image subspace are invariant under that scaling.

Spin10 covariance, common grade, and nonnull density extend the source identities to global polynomial maps. This is **not** a physical-null selector result. The five-dimensional constrained span must be tested on one regular parameter `A'=w1∧B`, where `i_p A'=B/2` and `P_G A'=p∧B/2`. The pointwise parameter `A=p∧B` cannot replace it because `P_G A=sA`. Intrinsic null-lattice corrections, higher and mixed grades, image-only relation descent, compensators, and other parents remain open.

Exact producer: `actual-image-curvature-fourform-grade18-full-eight-stream-rank.json` (SHA-256 `7fe043d29ef143804fb565c49ec34fa79702018190b8beadaabcec7a5d3efe1c`). Independent all-row audit: `actual-image-curvature-fourform-grade18-full-eight-independent-audit.json` (SHA-256 `4e08cf04e574d4be293a707373fc7988fb31132399351c8d832d1affd46ee0ee`).
