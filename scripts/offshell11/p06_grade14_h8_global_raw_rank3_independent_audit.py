#!/usr/bin/env python3
"""Independent h8 five-source raw target rank binder."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade14_h6_three_row_necessary_independent_audit import determinant

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade14-h8-global-raw-rank3.json"
GEOM = BASE / "actual-image-curvature-fourform-grade14-h8-four-geometric-global-independent-audit.json"
Q1 = BASE / "actual-image-curvature-fourform-grade14-h8-q1-dual-selected-independent-audit.json"
GAP = BASE / "actual-image-curvature-fourform-grade14-h8-boost-gap-independent-audit.json"
OUT = BASE / "actual-image-curvature-fourform-grade14-h8-global-raw-rank3-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = json.loads(PRIMARY.read_text())
    g = json.loads(GEOM.read_text())
    q = json.loads(Q1.read_text())
    gap = json.loads(GAP.read_text())
    assert all(x["passed"] for x in (p, g, q, gap))
    assert g["all_unit_input_columns_per_source"] == 65536
    assert g["exact_global_target_rank"] == 2
    assert p["five_complete_first_h8_source_names"] == [
        "q1-theta16-00100", "q3-theta20-00100", "q5-theta24-00100",
        "q7-theta28-00100", "q1-theta16-00100-copy1"]
    rows = []
    for geometric, q1 in zip(g["selected_three_rows"], q["rows"]):
        assert (geometric["input"], geometric["output"]) == (q1["input"], q1["output"])
        assert geometric["values"][0] == q1["values"][0]
        rows.append([geometric["values"][0], q1["values"][1], geometric["values"][1]])
    minor = determinant(rows)
    assert minor == p["three_by_three_determinant"] == 358008099580214520053760000
    assert p["four_geometric_global_target_rank"] == 2
    assert p["complete_five_source_global_raw_target_rank"] == 3
    report = {
        "schema": "p06-grade14-h8-global-raw-rank3-independent-audit-v1",
        "passed": True,
        "four_geometric_all_column_rank": 2,
        "q1_extra_three_row_minor": minor,
        "complete_five_source_raw_target_rank": 3,
        "selected_matrix_q1_geometric_q1_extra_q3_geometric": rows,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in (PRIMARY, GEOM, Q1, GAP)},
        "scope": "Exact raw target rank of five complete first-h8 strict regular-G4 source channels. This does not test the complete ambient h7 correction or yield a selector/no-go inference.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
