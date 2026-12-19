# Exact pure-cubic D9 obstruction by image-driven collocation

**The pure symmetric-traceless cubic D9 sector cannot fit the fixed-a,v M-free source.** A characteristic-zero dual kills all 20 domain columns and pairs to **8353/226800** with the stripped source. On the decisive 61-row panel the exact ranks are **11 and 12** before and after adjoining the source. No assertion is made about an image containing other allowed primitive types.

The initial 42-row pure-cubic fit passes exactly. The next 18 source comparisons, manifest 3 through 20, admit three genuine new pivots at indices **6, 7, 20**. All dependent rows in this prefix pass with the same coefficients. The exact pre-obstruction affine kernel has nine coefficient directions (including the eight global Koszul directions); no kernel direction was fixed to obtain the obstruction.

## Decisive row and dual

Manifest 21 is the stripped word `(0,1,2,4,8;17,20,27)`. Its actual source is `-151/6300`, evaluated by summing the defining sparse first-momentum paths at that word. Its candidate row is in the span of the 11 saved pivot rows. Those rows imply source `-13789/226800`; the difference is `8353/226800`. The pivot minor is

```text
98437841965866295636355113496047516354409983346474503072907264 i
/ 204800691833782196044921875
```

Use row IDs 0 through 41 for the sealed panel and 42 plus the manifest index for new rows. Multiply the normalized dual by 2076 to obtain this convenient integer-Gaussian relation:

| Row ID | Coefficient |
| ---: | ---: |
| 0 | -1058 |
| 4 | 1194 |
| 12 | 562 |
| 18 | -1458 |
| 19 | 1258i |
| 23 | -497 |
| 31 | -2072 |
| 41 | 1282i |
| 48 | 1428 |
| 49 | 1264i |
| 62 | -858i |
| 63 | 2076 |

This integer relation evaluates to `1445069/18900` on the source and to literal zero on each of the 20 pure-cubic domain coordinates. Therefore an additional direction of the global image, if it becomes visible on another panel, cannot repair this contradiction. The proof does not require attaining the global rank ceiling of 12 on the tested rows.

The compatible prefix adds 2,760 signed-orbit rows to the earlier coverage but does not extend to the 240-row decisive orbit. It is a common-prefix fit, not an assertion that every possible pure-cubic coefficient choice misses that particular orbit unconditionally. Source values were read only for new representatives 3 through 21. Representatives 22 through 26 have candidate reads only, and the remaining 128,184 literal rows have untested source values.

## Method and scope

Start with the eight-coefficient pure-cubic witness on the sealed 42 rows. It is a particular solution only. Keep all 20 domain coordinates, including the complete kernel of the old projection. For each new stripped orbit representative, first read its full pure-cubic row and eliminate by the current exact pivot minor. If the candidate residual is nonzero, admit the new pivot and bind its literal source; otherwise bind and test the source against the same row relation. The global image ceiling 12 bounds the number of further pivots but is not used to declare a row dependent.

Candidate reads are shared in panels of at most six representatives. The transported right packet is deduplicated by its full characteristic-zero weight and covector. Multiple left highest copies reuse the exact right Gram; each normalized exterior read uses the existing GMP degree-nine transpose and its depth-one control. The coefficients of the first closed panel and the remaining coupling freedom are read, not refit separately per representative. Each panel and isotype checkpoint persists. No old source, top calculation, or signed orbit enumeration was replayed.

A replay of the arithmetic auditor checks the exact pivot minor, the source substitution, the affine kernel dimension, and any dual pairing directly from all 20 labeled candidate coordinates and the bound source values. The conclusion applies only to the pure symmetric-traceless cubic D9 sector on the fixed-a,v M-free first-momentum projection. It does not constrain returns with other primitive types.

The third panel reached the existing two-million-entry exterior cache cap on the unsplit 73331 packet. The continuation reused the exact right packet and read the two disjoint row halves with the cap unchanged. The compiled exact Gram path, when used, verifies its returned solution by literal rational matrix multiplication.

[Literal receipt](p05_full32_metric_d9_cubic_collocation-20261203.json) · [Independent arithmetic audit](p05_full32_metric_d9_cubic_collocation-20261203-audit.json) · [Candidate stage receipts and trees](p05_full32_metric_d9_cubic_collocation-20261203-input.tgz). The driver and audit are `p05_full32_metric_d9_cubic_collocation.py` and `p05_full32_metric_d9_cubic_collocation_audit.py` in `scripts/offshell11`. To replay arithmetic only, extract the input archive and pass the literal receipt, extracted directory, and an output file to the audit driver. Its saved output is byte-reproducible.
