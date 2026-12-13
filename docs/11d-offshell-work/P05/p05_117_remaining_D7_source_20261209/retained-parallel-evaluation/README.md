# Standalone 117: the retained column 15

All thirteen signed odd-half-trace terminal values of the last column are audited. In row order 0 through 12, modulo 65521, they are:

    35656 44777 8551 42474 2712 64568 27861 54409 7052 41393 64833 14295 50762

The producer and independent terminal verifier were distinct. The raw values on rows 0, 1, 2 and 7 have their own adjacent evidence directories; the remaining rows are in this directory. Row 0 and row 7 were not reevaluated. The older rank-14 test was not rerun.

**Raw measurement is not prefix elimination.** [Rows 0 through 8](ledger/root-substitution.json) substitute on a single nested triangular prefix. [Row 9](ledger/row9-substitution.json) cancels with lower contribution 48252 and monic coefficient 19610. Its old-column value e11=5082 was recovered from [archive evidence](../row9-lower-qualification/): 83490 direct key hits give 1563; the 11 missing keys collectively give 3519, not zero. A second implementation using the old coefficient chart checked the result independently. No additional physical probe was required.

### Completed triangular reduction

| Row | New raw addresses | Raw column 15 | Lower response | Pivot | Monic coefficient |
| --- | ---: | ---: | ---: | ---: | ---: |
| 10 | 492 | 64833 | 3677 | 63018 | 4033 |
| 11 | 465 | 14295 | 58523 | 38340 | 36208 |
| 12 | 836 | 50762 | 37850 | 53229 | 60019 |

These are residues modulo 65521. Each row used only addresses absent from the accepted cache and its predecessors; an independent verifier checked the terminal terms and their domain. The ordered admission receipts are in `ledger/`. The [frozen certificate](ledger/frozen-13.json) verifies all thirteen cancellations, the conversion to the original column basis and the prefix determinant 61590. None of the coefficients was fit at a held-out site.

This establishes the adjusted fifteenth column, not its independence. See the [held-out test](../held-out-test/README.md) for the separate determinant.
