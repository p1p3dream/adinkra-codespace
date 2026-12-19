# Strict fourform330: exact remaining scalar map after the first five target grades

## Statement

For the strict fourform330 parent with $P_{320}D A_4=0$, the complete Spin9-invariant theta10-leading source has an **exact 42-dimensional necessary first-lift kernel** after imposing the regular local theta11 target equations through radical degree $j=5$. On that kernel, the $L_{330}$ scalar map at grades $j=4,ldots,8$ has exact rank **11**, with individual grade ranks **5, 2, 2, 1, 1**. The $j=3$ scalar map is zero, as established by the separate exact dual theorem.

The eleven nonzero scalar directions are visibility on a necessary space. They are **not** completed momentum lifts: theta11 target grades $j>5$, subsequent orders, $C_\sigma$, the intrinsic $\widehat F$ lattice, physical quotient and off-shell closure remain open. Pole or nonregular corrections are outside this screen.

## Exact calculation

The full rational target matrix through $j=5$ has 1,200 rows, 633 theta12 correction columns and 50 lower-compatible source-residual columns. A 551-by-551 correction minor is nonsingular over $\mathbb Q$. Solving it against all 82 other correction columns gives exact dependencies that vanish on **every one of the 1,200 rows**, so the correction rank is exactly 551. Eliminating those correction pivots from the 50 source columns leaves exact quotient rank eight. Its source kernel therefore has dimension $50-8=42$; all 42 source relations were checked on all 1,200 target rows, giving 50,400 exact zero identities.

The previously sealed 46-dimensional $j\leq4$ necessary scalar map was then restricted to these 42 exact source relations. The resulting 26-by-42 rational scalar matrix has rank 11. Rows 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24 and columns 9, 10, 11, 12, 13, 22, 23, 29, 30, 36, 39 give the explicit nonzero determinant

$$
-\frac{636966449379724913944590722025939528562665062400000}{7}.
$$

The exact grade ranks are $j=3:0$, $j=4:5$, $j=5:2$, $j=6:2$, $j=7:1$, $j=8:1$. Thus all eleven surviving scalar coordinates lie at $j\geq4$, but none is known to survive the omitted first-lift equations.

## Evidence

- [All-row rational export](../results/direct_splitting_fourform330_d1_20261031/theta12_full_j5_exact_allrows_export_v1.json), SHA `213fbe78e114c24faebc2d03914957c5000b6a83dc5f008b1a308abda471cc47`: binds all 1,200-by-683 exact rows. Its restriction to the prior 559 selected rows matches all 47,629 frozen entries exactly.
- [Exact kernel and scalar binder](../results/direct_splitting_fourform330_d1_20261031/theta12_full_j5_exact_kernel_binder_v1.json), SHA `82c79f243e83daa67e590f49fecbe89c853d0be873c93887ce8b99a3f45b5d91`: 82 correction dependencies, quotient rank eight, 42 source relations, 50,400 target identities, and the rank-11 scalar minor.
- [Independent full-row and scalar audit](../results/direct_splitting_fourform330_d1_20261031/theta12_full_j5_exact_kernel_independent_binder_v1.json), SHA `b0610f123e95d075658ecee1331d0f6cc6657f83dcd9f7dc1f2bb57e99c8c2e9`: independently reassembles all 1,200-by-683 rational entries, replays the exact solve and all identities, and verifies the 26-by-42 scalar rank and determinant.
- [Prior $j=3$ no-scalar theorem](direct-splitting-fourform330-320-theta10-j3-full-j5-first-lift-no-scalar-20261101.md), SHA `087953936e22e691af9448e3428cd553f18a7214d4d2c6c689bd5a4c332b1ac9`: two target-side rational duals establish the $j=3$ vanishing independently of this rank calculation.

The earlier one-prime 42-dimensional kernel and rank-11 scalar result was only diagnostic. The all-row rational solve and independent replay above provide the characteristic-zero result.
