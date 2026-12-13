# Standalone 117: the fifteenth pole condition

**Measured result:** the 15-by-15 determinant on the prescribed retained and held-out rows is **41493 modulo 65521**, not zero. The necessary pole matrix on these fifteen columns has rank 15 over this field. This is a physical result on the selected input, not the witness determinant for the two abstract row functionals.

| Evidence | Result modulo 65521 |
| --- | ---: |
| Frozen 13-by-13 determinant | 61590 |
| Previously admitted h(s), not reread | 841 |
| New h(t): archive contribution + 3828 fresh addresses | 52326 + 21827 = 8632 |
| Signed Schur determinant D: archive contribution + 95 fresh addresses | 22132 + 41695 = 63827 |
| Full determinant | 61590 × 63827 = 41493 |

Rows 10 through 12 were admitted in order after new reads of exactly 492, 465 and 836 addresses, respectively. The [frozen 13-row ledger](p05_117_remaining_D7_source_20261209/retained-parallel-evaluation/ledger/frozen-13.json) fixes both column operations. Their determinant is one. At the two held-out rows the only combination needed was D = 841 g(t) − 8632 g(s). We evaluated D as one functional on the original seed, without fitting either held-out value or physically measuring either g value separately. All 95 final addresses were disjoint from the new h(t) acquisitions and the known per-address archive. Historical scalar-only records were not converted to per-address observations.

**Evidence:** [h(t) admission](p05_117_remaining_D7_source_20261209/held-out-test/ht/admitted.json), [D admission](p05_117_remaining_D7_source_20261209/held-out-test/D/admitted.json), [independent signed join](p05_117_remaining_D7_source_20261209/held-out-test/schur-verified.json), [full minor](p05_117_remaining_D7_source_20261209/held-out-test/minor.json), [second algebra check](p05_117_remaining_D7_source_20261209/held-out-test/independent-minor.json) and [Lean arithmetic](p05_117_remaining_D7_source_20261209/held-out-test/PoleMinor.lean). No accepted row was physically replayed. Lean checks the arithmetic, not the origin of the measurements.

**What it decides.** A nonzero reduction of an integral-model minor proves the original minor is nonzero. On the [archived characteristic-zero identification](p05_117_remaining_D7_source_20261209/held-out-test/full-minor-reduction.md), there is therefore no nonzero combination left in the [15-dimensional odd order-one space](p05_117_selected_odd_shared_matrix_20261208.md). This is the entire coefficient space that can contribute to the normalized count-five ordinary read for this selected copy, not the entire ambient space. Other orders and even parity cannot supply that read. Under the [matched comparison and bottom four-form criterion](p05_117_fourform_generates_matched_wave_20261209.md), the matched image consequently misses the bottom 330 at zero and is proper in its reflexive wave. It does not follow that only the 330 is missing.

The physical audit proves the finite-field determinant directly. The [source checks in the original frame](p05_117_remaining_D7_source_20261209/held-out-test/common-reduction-lineage.md) separately address the charge pair, compact spin, signed exterior maps, Ward chart and corrected center action. The characteristic-zero conclusion uses a common local integral reduction for the original operator entries and rows; denominator samples or an arbitrary lift of modular entries are not a standalone proof of that premise. Generic rational simplicity, simplicity of the 256-state nonzero-null wave, and vertex reducibility/indecomposability are separate [representation results](p05_117_irreducibility_verdict_20261209.md). No kinetic construction or conclusion about other copies follows.

The [completed fixed-source audit](p05_117_remaining_D7_source_20261209/held-out-test/reduction/final-handoff.md) independently reconciles the six higher columns with their retained input banks. It confirms the source interpretation, not an additional measurement.
