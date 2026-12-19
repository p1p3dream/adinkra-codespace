#!/usr/bin/env python3
"""Versioned rejection of a nine-channel selected11 target projection."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
NINE = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-input0-module-rank-v1.json"
NINE_AUDIT = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-input0-global-rank-independent-v1.json"
FULL21 = BASE / "actual-image-curvature-fourform-grade10-h12-full21-row0-2-dual-independent-v1.json"
BASIS = BASE / "actual-image-curvature-fourform-grade10-h14-two-row-necessary-binder-v1.json"
JOINT = BASE / "actual-image-curvature-fourform-grade10-h12-h14-selected11-joint-raw-injectivity-v1.json"
JOINT_AUDIT = BASE / "actual-image-curvature-fourform-grade10-h12-h14-selected11-joint-raw-independent-v1.json"
FACTOR = BASE / "actual-image-curvature-fourform-grade10-h12-selected11-image-factor-linear-algebra-v1.json"
FACTOR_AUDIT = BASE / "actual-image-curvature-fourform-grade10-h12-image-factor-linear-algebra-independent-v1.json"
OLD_NOTE = BASE / "actual-image-curvature-fourform-grade10-selected11-h12-h14-raw-target-module-20261101.md"
H14 = BASE / "actual-image-curvature-fourform-grade10-h14-selected11-global-raw-rank-independent-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-nine-pivot-projection-retraction-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = (NINE, NINE_AUDIT, FULL21, BASIS, JOINT, JOINT_AUDIT,
             FACTOR, FACTOR_AUDIT, OLD_NOTE, H14)
    receipts = {path: json.loads(path.read_text()) for path in paths if path.suffix == ".json"}
    nine, full, basis = receipts[NINE], receipts[FULL21], receipts[BASIS]
    assert all(item["passed"] for item in receipts.values())
    assert nine["source_pivot_indices"] == [1, 2, 3, 10, 11, 12, 15, 17, 26]
    source_row = [0] * 38
    for entry in full["source_rows"]:
        source_row[entry["index"]] = entry["raw_row_value"]
    assert len(full["source_rows"]) == 21
    pivot_row = nine["pivot_channel_rows"][0]
    assert nine["pivot_output_states"][0] == 2
    assert all(source_row[index] == value
               for index, value in zip(nine["source_pivot_indices"], pivot_row))
    branches = {}
    for sign in ("plus", "minus"):
        vectors = [[Fraction(x) for x in row]
                   for row in basis["branches"][sign]["remaining_full38_source_basis"]]
        assert len(vectors) == 11
        truncated = [sum(vector[index] * value
                         for index, value in zip(nine["source_pivot_indices"], pivot_row))
                     for vector in vectors]
        complete = [sum(vector[index] * source_row[index] for index in range(38))
                    for vector in vectors]
        assert all(value == 0 for value in complete)
        assert any(value != 0 for value in truncated)
        first = next(i for i, value in enumerate(truncated) if value)
        assert first == 1
        branches[sign] = {
            "certified_selected_source_dimension": 11,
            "complete_twenty_one_channel_row_0_to_2": [str(x) for x in complete],
            "omitted_twelve_channel_projection_error_first_index": first,
            "nine_channel_truncated_row_value_at_first_index": str(truncated[first]),
            "complete_row_value_at_same_index": "0",
        }
    rejected = (NINE, NINE_AUDIT, JOINT, JOINT_AUDIT, FACTOR, FACTOR_AUDIT, OLD_NOTE)
    report = {
        "schema": "p06-grade10-h12-nine-pivot-projection-retraction-v1",
        "passed": True,
        "rejected_selected11_inferences": {str(path.relative_to(ROOT)): sha(path) for path in rejected},
        "preserved_arithmetic_scope": "The nine individual h12 channel input-zero all-charge maps and their rank-nine 188-output minor remain valid as a calculation on a nine-dimensional coordinate subspace before embedding the selected11 family. The complete h14 selected11 global raw-rank-two result remains valid. The weighted image-factor ambient raw-row scans, if independently confirmed, concern one literal output combination but do not factor through normalized-nonnull Fhat on selected11 under the invalid nine-channel projection.",
        "branches": branches,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
        "scope": "This sidecar rejects the h12 selected11 rank-nine, joint h12+h14 rank-eleven, and conditional image-reduction conclusions of the listed receipts and note. The selected11 source vectors have nonzero coefficients on twelve omitted h12 channels. Complete full21 h12 row0 to2 is zero on selected11, while the truncated nine-channel row is nonzero. A corrected all21-channel target projection is required before any selected11 h12 raw rank or selector claim.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
