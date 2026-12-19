# Independent 42-row arithmetic assembly

The release Rust checker consumes only the eight arithmetic audit receipts, their eight production arithmetic receipts, and the corresponding seed-free source manifests. It never opens the seed or any physical coefficient bank. It hash-binds each input, checks the exact production map ID order, checks source map ID sets at every row, matches the full receipt row order and repeated values, and compares the selected minor of each constituent audit. The full join checked 252 repeated vacuum entries.

| Panel | Rank over F65521 | Independently selected minor | Published minor, independently recomputed |
|---|---:|---:|---:|
| 42 × 35 | 35 | 52229 | 61708 |
| 42 × 40 | 38 | 54239 | 31442 |

Independent pivots scan columns in reverse order and prefer the bottom admissible row. Each determinant is computed by arbitrary-integer fraction-free Bareiss on the chosen original residue representatives, asserting exact divisibility at each step and reducing only the final integer mod 65521. A separate modular determinant calculation matches the independently selected minor. The full integer determinants in the receipts are not reconstructed physical rational determinants.

The canonical modular kernel, computed separately with increasing-column reduced echelon form, has free column indices 38 and 39 (zero-based), the j8-g0-s560-k1 and j8-g0-s560-k2 directions with the named transport hash in the receipt. Each vector has its corresponding free coordinate 1 and the other 0. Both were substituted against all 42 original rows and give zero. The modular nullity is two; without an independent characteristic-zero upper bound on this observation matrix's rank, the characteristic-zero kernel need not have dimension two.

Run the release executable with the vacuum receipts directory, a binding TSV, and an optional existing combined arithmetic receipt to cross-check the published minor. For the full run the bindings are vacuum_20261209/full-join-parents.tsv and combined-40.json. For the prefix use the local prefix-parents.tsv and combined-35.json. The two JSON outputs include the compact-layout matrix digest, original row order, hashed parents, independent minors, and canonical kernels.

The separate append executable accepts the pinned full-40 audit, the pinned published 38-minor receipt, and a hash-bound original two-row receipt with the full ordered 40-column roster. It rejects projected or shortened rows. It uses the published 38 row indices then appends (1,82,30) and (1,140,114) in that order. In addition to exact Bareiss on the literal 40-square residue matrix, it cross-checks the result against 31442 times the two new rows evaluated on the canonical kernel. The two 2-column projected rows alone are not treated as a literal matrix input.
