#!/usr/bin/env python3
"""Independent exact two-row h13 necessary reduction."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade12-h13-second-row-necessary-reduction.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-h13-second-row-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"] and primary["post_h11_source_dimension"] == 8
    assert primary["selected_rows"] == [[2452, 1641], [46241, 45673]]
    for path, expected in primary["input_sha256"].items():
        assert sha(ROOT / path) == expected
    first = json.loads((P06 / "actual-image-curvature-fourform-grade12-h13-first-row-independent-audit.json").read_text())
    assert first["passed"] and first["necessary_remaining_dimension"] == 7
    rows = [json.loads((P06 / f"actual-image-curvature-fourform-grade12-h13-row{s}-independent-audit.json").read_text())
            for s in (2452, 46241)]
    assert all(x["passed"] for x in rows)
    minors = {}
    for branch in ("plus", "minus"):
        a, b = [[int(x) for x in row["branches"][branch]["projected_row"]] for row in rows]
        assert len(a) == len(b) == 8
        minor = a[3] * b[5] - a[5] * b[3]
        assert minor == 1623266898739200000
        minors[branch] = str(minor)
    correction = {}
    for degree, count in ((12, 78436), (10, 335372), (8, 532214), (6, 335372), (4, 78436)):
        name = (f"actual-image-curvature-fourform-grade12-h13-n12-row46241-independent-audit.json" if degree == 12
                else f"actual-image-curvature-fourform-grade12-h11-{'n10' if degree == 10 else f'lower-n{degree}'}-row46241-independent-audit.json")
        data = json.loads((P06 / name).read_text())
        assert data["passed"] and all(x["all_rows_zero"] for x in data["entries"])
        assert sum(x["raw_target_weight_columns"] for x in data["entries"]) == count
        correction[str(degree)] = count
    n2 = json.loads((P06 / "actual-image-curvature-fourform-grade12-h3-new-rows-n2-independent-audit.json").read_text())
    assert n2["passed"]
    n0 = json.loads((P06 / "actual-image-curvature-fourform-grade12-h11-lower-n0-four-rows-independent-audit.json").read_text())
    row = next(x for x in n0["rows"] if x["unit_input_output"] == [46241, 45673])
    assert all(x["selected_Fhat_row"] == [0, 0] for x in row["sectors"])
    report = {
        "schema": "p06-grade12-h13-second-row-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "independent_two_row_rank_both_branches": 2,
        "independent_basis_minors": minors,
        "note": "Independent primitive residual basis differs from producer integer normalization; both exact minors are nonzero.",
        "second_row_raw_correction_zero_columns": correction,
        "post_h11_dimension": 8,
        "necessary_remaining_dimension": 6,
        "scope": "Scoped necessary 8-to-6 reduction on two h13 rows in homogeneous grade12 strict regular-G4 common-parameter class. Third h13 row and higher heights remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
