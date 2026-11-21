#!/usr/bin/env python3
"""Bind complete same-literal-row lower correction replays for grade10 h6."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
N3 = [
    P06 / "actual-image-selector-grade18-h4-n3-first-row-independent-audit.json",
    P06 / "actual-image-selector-grade14-h4-n3-first-raw-independent-audit.json",
    P06 / "actual-image-selector-grade14-h4-n3-second-raw-independent-audit.json",
]
N1 = [
    P06 / "actual-image-curvature-fourform-grade10-h6-n1-first-row-independent-audit-v1.json",
    P06 / "actual-image-selector-grade14-h2-n1-weight-row-independent-audit.json",
]
ROWS = [(54817, 26898), (6169, 5739), (46241, 27058)]
OUT = P06 / "actual-image-curvature-fourform-grade10-h6-lower-n3-n1-independent-binder-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    n3 = [json.loads(path.read_text()) for path in N3]
    n1 = [json.loads(path.read_text()) for path in N1]
    assert all(x["passed"] for x in n3 + n1)
    sectors_n3 = [1197, 2447, 2447, 4791, 13602]
    for (inp, output), receipt in zip(ROWS, n3):
        assert len(receipt["entries"]) == 5
        assert [x["raw_target_weight_columns"] for x in receipt["entries"]] == sectors_n3
        assert all(x["unit_input_output"] == [inp, output] and x["all_rows_zero"]
                   for x in receipt["entries"])
    first = n1[0]
    assert len(first["rows"]) == 1
    assert (first["rows"][0]["input"], first["rows"][0]["output"]) == ROWS[0]
    assert first["rows"][0]["raw_weight_counts"] == [24, 63, 63, 135, 351]
    others = {(r["input"], r["output"]): r for r in n1[1]["rows"]}
    for key in ROWS[1:]:
        assert others[key]["raw_weight_counts"] == [24, 63, 63, 135, 351]
    out = {
        "schema": "p06-grade10-h6-lower-n3-n1-independent-binder-v1",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in N3 + N1},
        "literal_rows": [list(x) for x in ROWS],
        "N3_raw_weight_columns_per_row": sum(sectors_n3),
        "N1_raw_weight_columns_per_row": 636,
        "all_three_lower_rows_zero": True,
        "scope": "Complete ambient lower h5 correction sN3+s²N1 rows are zero on all raw type768 target-weight columns at each of three exact literal rows. N5 and source target rank are separate.",
    }
    assert not OUT.exists()
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
