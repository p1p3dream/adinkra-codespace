# D9 symmetric-cubic projection and a common exact 42-row lift

**Complete cubic projection: rank 8 over Q(i), with all 20 domain copy pairs accounted for.** The union with the old eight columns also has rank eight, so the cubic sector adds exactly one dimension to the saved rank-seven image.

The first added cubic direction, `93111;0,0` in doubled highest-weight notation, restores exact membership on the 39 sealed rows plus manifest 0, 1, and 2. The same coefficient vector is used on all rows. This is a lift for the specified first-momentum source projection, not a solution of all theta-nine or theta-eleven equations.

## Frozen quotient and exact lift

Keep all eight old columns, including the first column spanning the old kernel. It is literally zero on all 42 rows. Use the saved pivots `(0,4,12,18,19,23,31)`; subtract the unique linear combination of these rows agreeing on the seven independent old columns. The stripped quotient source vanishes except at row 41 (manifest 2), where it is `-1487i/201600`. The new direction has quotient read `-32055296i/11475` there and zero on every other quotient row. The exact quotient ratio is `75837/28721545216`.

On the original eight columns followed by `93111;0,0`, the common exact coefficient vector is

```text
0
29684388985327/5606854684200000
-1253008/28707875
-5718053/688989000
13090555257/553763425600
8346174197/553763425600
9810093i/69042176000
-172329i/4006912000
75837/28721545216
```

Direct substitution gives 42 zero residuals. Both the coefficient and augmented ranks of this lift panel are eight. The minor in columns 1 through 8 on the seven inherited pivot rows followed by row 41 is `47427399450896679510753673216/30243684527578125`.

The old eight, source, and signed-orbit multiplicities are reused from the frozen receipts. The new column is an equivariant symmetric-traceless cubic `D9` direction multiplied by the same `Theta(v)`. Therefore it has the same signed transport law on these fixed-`(a,v)` M-free rows and the same structural zero when Theta is absent. Manifest entries 0 through 2 add 360 theta-present rows to the previous 961,548, giving **961,908 theta-present** and **1,821,820 theta-absent** certified rows. **131,184 theta-present rows in 788 orbits remain untested**. The transfer adds no claim about other spinor points, omitted momentum-support rows, or higher companion equations.

## Cubic domain coverage and exact normalization

Match the two highest-weight decompositions of the symmetric-cubic domain, keeping every multiplicity pair: 20 domain directions and a pre-projection Koszul image of dimension 12. The 42-row linear image can have smaller rank. Screen the 16 affordable, previously untouched pairs over the same good prime, using all 42 coordinates. The prior `33333;0,0` column had only 39 reads and must be extended before it counts as coverage. The two old `71111` columns are bound from exact receipts. The screen promoted only one quotient gain, not a sequence of source fits.

For the formerly capped `33111;0,0` exterior slice, process exact singleton equations and signed two-variable identifications before sparse elimination. This reduces **16,093 variables to 7,083** without raising the 13,000-variable solver cap. The reduced 31,462-row matrix has a 7,082 pivot minor with unit 48516 modulo 65521. The recovered one-dimensional highest vector satisfies all 42,894 original exact raising equations. This pair has all 42 exact coordinates.

Two coordinate-wise highest reconstructions were ambiguous at the screen prime. A centered common-denominator lift with denominators 1440 for `53331;1,0` and 1620 for `53311;2,0` yields full exact raising kernels with the original free coordinates normalized to one. The retry contains only these two pairs, not copies already promoted.

The promotion uses characteristic-zero raising and trace checks, a normalized exact right Gram, and an integral degree-nine exterior transpose with a separate depth-one control. For columns with a prior residue, the exact evaluation reduces to it. All source-independent rank checks use full normalized columns. The exact span audit records basis rows, minor, and coefficients expressing each certified column in the chosen basis; these independently verify the rank upper bound on the certified copy set.

The eight pure-cubic pivot copies, in minor order, are `71111;0,0`, `71111;1,0`, `33111;0,0`, `33333;0,0`, `53111;0,0`, and the three `53311;i,0` for `i=0,1,2`. On rows `(0,4,12,18,19,23,31,41)` their exact determinant is `166542357147913386542098653867685725123641344/11331780853271484375`. All 20 read columns lie in this basis by exact substitution, including the previously partial `33333;0,0`. Projection thus loses four dimensions from the 12-dimensional pre-projection image. The span audit also checks the one-dimensional seven-pivot quotient on all 20, not only the column used in the fit.

[Exact promotion](p05_full32_metric_d9_cubic_complete-20261203.json) · [Common fit and span audit](p05_full32_metric_d9_cubic_complete-20261203-audit.json) · [Modular screen](p05_full32_metric_d9_cubic_complete-20261203-screen.json) · [Common-scale retry](p05_full32_metric_d9_cubic_complete-20261203-retry.json) · [Compressed 33111](p05_full32_metric_d9_cubic_complete-20261203-reduced.json) · [Replay inputs](p05_full32_metric_d9_cubic_complete-20261203-input.tgz).

The local replay drivers are `p05_full32_metric_d9_cubic_complete.py`, `p05_full32_metric_d9_cubic_complete_exact.py`, `p05_full32_metric_d9_cubic_small_restart.py`, and `p05_full32_metric_d9_cubic_complete_audit.py` under `scripts/offshell11`. No source, earlier orbit, or top calculation was repeated.

For a lightweight replay of the final algebra, pass `-screen.json`, `.json`, `-reduced.json`, and a new output file to the audit driver, with `--retry -retry.json` using the corresponding full artifact paths. It reconstructs the pivot minor and verifies all exact spanning and membership coefficients without a source or exterior rerun. The archive also carries the native exact `93111` packet for direct contraction replay using the degree-nine argument.
