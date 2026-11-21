#!/usr/bin/env python3
"""Independently bind the first correction-clean grade-eight h7 row."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OLD = BASE / "actual-image-curvature-fourform-grade8-h7-row0-296-full47-necessary-binder-v1.json"
INDEPENDENT = BASE / "actual-image-curvature-fourform-grade8-h7-row0-296-n6-independent-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade8-h7-row0-296-full47-necessary-binder-v2.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    old, independent = [json.loads(path.read_text()) for path in (OLD, INDEPENDENT)]
    assert old["passed"] and independent["passed"]
    assert old["selected_necessary_source_dimension_after_h7_row"] == 22
    assert [item["raw_target_weight_columns"] for item in independent["entries"]] == [57415, 110271, 57415, 110271]
    assert all(item["unit_input_output"] == [0, 296] and item["all_rows_zero"]
               for item in independent["entries"])
    assert independent["direct_720_permutation_controls"] == 6
    result = {
        "schema": "p06-grade8-h7-row0-296-full47-necessary-binder-v2",
        "passed": True,
        "literal_row": [0, 296],
        "ranks_by_branch_after_h5": old["ranks_by_branch_after_h5"],
        "selected_necessary_source_dimension_after_h7_row": 22,
        "N6_independent_raw_columns_checked": 335372,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (OLD, INDEPENDENT, Path(__file__))},
        "scope": "Full-47 source row plus independent exact N6 raw ambient replay and previously audited N4, N2, N0 correction checks. One selected necessary h7 row, not full h7 coverage or irreducibility.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
