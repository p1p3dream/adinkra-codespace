# Standalone 117: first two physical spinor pole pivots

On the [40-dimensional normalized spinor reference sector](../p05_117_spinor1408_scaling_20261209/README.md), two necessary raw poles on the lowest boost input give rank **two**. Both have radical lambda grade 3 and full dual radical exterior mask 65535, hence literal count 3 and exponent −1 in δ. They are not vacuum-chart theta-zero pole proxies. With straight and unscaled geometric center columns, the matrix modulo 65521 is

| vacuum-left t, right u | straight | center |
|---|---:|---:|
| 22, 0 | 43446 | 0 |
| 24, 1 | 0 | 33957 |

Its determinant is 24986. The rational basis multiplies the second column by c, giving determinant **32744**. Both are units, so there is no regular nonzero combination *within the two-dimensional paired Fock 0/16 subspace* under the declared good-prime identifications. In the full 40-dimensional problem these two equations leave dimension at most 38, not a prohibition on adding other directions to cancel the poles. They give no ordinary membership verdict. See the [generic extension, deck and center proof](../p05_117_spinor1408_scaling_20261209/vacuum-center.md).

The selected seed is pinned to 8bc08b2b8c8f35552da80034b46aba42b36656c26b884a326570bd55d2ff1796. Exact compact spin action gives a unique highest active mask 128 at doubled weight (3,1,1,1); it generates exactly 128 dimensions. A signed transpose finds theta-zero read 22075. Independent forward native number projection gives the same read and satisfies all 16 annihilation equations throughout its 65,536-mask sector. Restoring the actual top gives −22075 = 43446. The second pivot uses a 4−r center pullback and the genuine target top vacuum-unit ratio. Two independently implemented algorithms agree on both rows; [pairaudit.json](pairaudit.json) records forward values and both determinants. No accepted four-form pole or site 1401 was replayed.

## Reducing creator work for every higher column

At the reference norm write C_i=R_i+cγ_i for a positive creator. Its partner dual is proportional to R_i−cγ_i. For a genuine Fock vacuum v, R_i v=cγ_i v. The radical R_i anticommutes with the active left γ's. Therefore, for any homogeneous Clifford product P of parity k,

    C_i P v = c (γ_i P + (−1)^k P γ_i) v.

For an antisymmetrized degree-k word, the term in parentheses is twice exterior multiplication by label i in the Clifford algebra. Induction gives C_I v=(2c)^|I| γ_[I] v. In the paired native Witt basis the antisymmetrized word acts as a signed partial permutation on the left mask: for an occupied pair use γ_b γ_(15-b) − h_b; unpaired factors are ordinary Clifford letters. In particular the radical theta mask does not change. This works **only on actual vacuum states** (including a stabilizer derivative if it stays in the vacuum). It is not an identity on arbitrary cochains.

[Source](src/bin/shortcut.rs) and [control](shortcut.json): 24,903,680 coefficient comparisons with successive native creators, 190 distinct words including all 120 pairs and examples of every degree through 16, both right parities. Zero physical seed reads in this control. This is an algebraic work reduction, not a GPU timing claim.

## Reproducibility

In this directory build with `cargo build --locked --offline --release`. The named numeric binaries print JSON to stdout. For the gamma input use the repository's `results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin`; use the pinned active84.json only for archived compact root labels. For the seed use the pinned original compressed D_eta-single117-equation.json.gz. For tables use `../p05_117_remaining_D7_source_20261209/held-out-test/reduction/ward-local/inputs/tables.json`.

    compact GAMMA ACTIVE84
    vacuum SEED compact.json
    gzip -dc SEED | forward vacuum.json
    pole vacuum.json forward.json SEED
    pair TABLES SEED pole.json
    gzip -dc SEED | pairaudit pair.json pole.json
    shortcut

The pair screen stops on first independent row in its declared bounded ordering. Its post-load timing is non-deterministic; arithmetic receipts are deterministic.

## Independently verified four-direction test

The two degree-two source maps add two independent pole constraints to the paired vacuum calculation. On the marked lowest input, ordering rows by (lambda grade, left mask, right mask), every row has full dual mask 65535. The columns are the straight vacuum, c times its center, and the minus/plus degree-two maps in that order.

| Row | straight | c center | degree-two minus | degree-two plus |
|---|---:|---:|---:|---:|
| (3,22,0) | 43446 | 0 | 2319 | 40335 |
| (3,24,1) | 0 | 52724 | 49001 | 18200 |
| (1,157,18) | 0 | 0 | 14430 | 51091 |
| (1,195,37) | 0 | 49372 | 8487 | 35353 |

The determinant is **14629 mod 65521**. This is a rank-four lower bound on the necessary pole map, hence at most 36 of the 40 dimensions can survive jointly, under the documented characteristic-zero identifications. It does not establish membership or nonmembership of the bottom spinor. The two chirality columns use the split coefficient field, not an assumption that each split vector is rational.

The [independent numeric audit](independent.json) consumes eight independently constructed, sorted [native stencils](j2-stencils/). Unlike the forward number polynomial and the production ordered-projector code, its reader derives each projected covector from the right annihilation identities P0 C_j=0. For any nonempty exterior mask remove its first set bit j. The two other terms of the annihilation identity involve that smaller mask or the same mask with the opposite bit also removed, giving a triangular recurrence. The empty-mask coefficient is 2^(-16) = 61153 mod 65521 in every sector, as measured in [the synthetic unit tests](units.json). It parses the 216712 original seed entries independently. All 9964 signed list entries were included. The four-by-four determinant was computed by elimination, with an independent row swap reversing its sign. The historical rank.json records the earlier, provisional stage.

    independent THIS_DIRECTORY ORIGINAL_SEED_GZIP ORIGINAL_TABLES_JSON

The working [physical batch](batch.json) has 18 measured candidate row pairs, not 18 independent conditions. Its subsecond post-load time excludes source construction and independent audit. No accepted four-form site was rerun.

## Full degree-two frame: ten independent constraints

The complete eight-dimensional degree-two frame was evaluated at the marked input, with both degree-zero vacuum directions retained. On 18 weight-compatible pole rows, the first ten rows and all ten columns have determinant **15779 mod 65521**. The two earlier degree-two trial columns are not counted again. The generic split directions are paired with their reflected degrees by the previously fixed descent.

* [Production](frame8-batch.json) uses partial permutations on genuine vacua, reconstructs the columns after subtracting two known template components, and computes the remaining native sums.
* [Independent numeric audit](frame8-audit.json) uses the original, unsubtracted stencils, not production residuals. It checks all 219680 signed terms on the 18 sites. All 180 matrix entries agree, including the two vacuum controls on each row.
* [Independent determinant by signed subset expansion](join-j2.json) uses no field division and reproduces 15779. The ordered, exact source maps and their Clifford bridge are in the [Hom-frame package](../p05_117_spinor1408_hom_frame_20261209/README.md). The independent [stencil compiler and hashes](../p05_117_spinor1408_vacuum_transport_20261209/j2-eight-leaves18.json) bind the actual geometry.

Under the stated characteristic-zero identifications the full necessary pole map therefore has rank at least ten. At most **30 of its 40 directions** can survive together. There is no nonzero regular solution supported only on the paired degree-zero and degree-two sectors. Other degrees can still cancel the measured poles. This does not decide the 1408 question.

## Two additional degree-four maps

The [explicit quartic source](../p05_117_spinor1408_higher_grade_preflight_20261209/README.md) yields two separate chirality maps. Independent source stencils apply the full 24-term Clifford antisymmetrizer, whereas production uses the paired-mask shortcut. The [numeric audit](grade4-audit.json) verifies every entry. Joining those two columns to the previous ten gives determinant **34108 mod 65521** on the first twelve natural rows. The [joint certificate](join-j2-j4.json) verifies each parent minor and computes the full twelve-column minor by signed subset expansion. Consequently at most **28** of the 40 directions remain. This is not a rank ceiling, an ordinary-wave read, or a 1408 verdict. The separate next-sites.tsv only reserves 24 disjoint admissible raw rows in case more than 18 pivots are needed.

### Source-frame qualification for higher grades

A new exact exterior consistency control failed for the abstract quartet (0,3,5,9): the old pair map takes all three pair partitions to native products with a repeated creator. Consequently the old abstract-to-native pair table is **not** the exterior square of an invertible degree-one conversion in the attempted labeling. Do not use its wedge to convert the full abstract degree-four frame. This is distinct from the hand-built grade-four maps above, which start with vector three-forms and wedge the already-native pairs.

The numeric determinants in this note are unchanged. For now, promotion of the pair-dependent dimensions to the intended operator family is held pending the direct native creator-commutator audit. In degree two an intertwiner of exterior squares can exist without coming from a degree-one intertwiner. The grade-zero two-column test does not use the disputed conversion.

### Exact resolution and the 25-column joint certificate

The qualification hold above is resolved by the [direct native commutator audit](../p05_117_spinor1408_vacuum_transport_20261209/pair-commutator-audit.json). For the original degree-two conversion, all 5400 generator-column identities hold over Q(c), not just in the residue field. Its failure to be induced by a degree-one map matters for taking higher powers, not for using the degree-two map itself. The full degree-four calculation instead uses the independently qualified odd single-creator graph and its signed exterior fourth power. It does **not** wedge the old abstract pair conversion.

All 13 abstract degree-four maps now have physical evaluations on two disjoint panels. The [first audit](fullj4-18-audit.json) and [second audit](fullj4-24-audit.json) consume 853144 and 1221398 signed terms, respectively. The 24 newly measured sites are not additional rank by themselves. Joining 2 vacuum, 8 degree-two, 13 degree-four and 2 explicitly constructed degree-six columns produces [combined-25.json](combined-25.json), SHA-256 74b4dc0c75e66acc97abdf0836f1b12bdeb4e0e05d5d32bd08ee7ec7b9fc13b4. All 42 sites have all 25 coordinates. The selected minor has determinant **53229 mod 65521**, with no pilot direction counted twice. Under the documented good-prime identifications there are at most **15 of 40** directions remaining in the necessary-pole kernel. No result on the ordinary spinor read follows from this upper bound alone.

## Final: no remaining direction

The [full 40-direction decision and its scope](../p05_117_bottom_spinor1408_exclusion_20261209.md) supersede every intermediate bound above. The 42-row matrix in combined-40.json only reached rank 38. The two additional independently evaluated literal rows give the full 40-by-40 minor, residue 4003. The [independent final audit](../p05_117_spinor1408_final_matrix_audit_20261209/terminal-40-audit.json) binds all original column IDs, rows and frozen checks.
