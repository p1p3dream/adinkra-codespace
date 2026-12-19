#!/usr/bin/env python3
"""Independent graded-boost check of the grade-14 h8 source gap."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade14_h6_three_row_necessary_independent_audit import rank

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade14-h8-preflight.json"
FULL = BASE / "actual-image-curvature-fourform-grade14-full20-rank.json"
HEIGHT = BASE / "actual-image-curvature-fourform-grade14-source-height-inventory.json"
PREV = BASE / "actual-image-curvature-fourform-grade14-h6-three-row-necessary-reduction.json"
Q2 = BASE / "actual-image-curvature-fourform-grade14-q2-h6-filtered-jets.json"
GEOM = BASE / "actual-image-curvature-fourform-grade14-h6-geometric-jets.json"
OUT = BASE / "actual-image-curvature-fourform-grade14-h8-boost-gap-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    p = json.loads(PRIMARY.read_text())
    full = json.loads(FULL.read_text())
    height = json.loads(HEIGHT.read_text())
    prev = json.loads(PREV.read_text())
    q2 = json.loads(Q2.read_text())
    geom = json.loads(GEOM.read_text())
    assert all(x["passed"] for x in (p, full, height, prev, q2, geom))
    assert [x["name"] for x in height["ordered_columns"]] == full["ordered_columns"]
    by_name = {x["name"]: x for x in q2["entries"] + geom["entries"]}
    assert len(by_name) == 6
    expected = {
        "q2-theta18-00010": (14, 6, 0),
        "q2-theta18-00010-copy1": (14, 6, 0),
        "q2-theta18-10100": (14, 6, 0),
        "q4-theta22-00010": (10, 4, 1),
        "q6-theta26-00010": (6, 2, 2),
        "q8-theta30-00010": (2, 0, 3),
    }
    checks = []
    for name, (degree, radial, order) in expected.items():
        entry = by_name[name]
        assert (entry["formal_degree"], entry["radical_degree"], entry["s_order"], entry["height"]) == (
            degree, radial, order, 6)
        q = int(name[1:name.index("-")])
        m = q - 1
        assert (m + radial - degree // 2) // 2 == order
        assert (m + radial - degree // 2) % 2 == 0
        assert q + degree // 2 == 9
        nxt = radial + 2
        if nxt <= degree:
            next_order = (m + nxt - degree // 2) // 2
            assert next_order == order + 1
            assert nxt + 2 * next_order == 10
        checks.append({"name": name, "first_h": 6, "next_h": 10 if nxt <= degree else None})

    first_h8 = height["by_first_height_lower_bound"]["8"]
    assert first_h8 == p["h8_first_source_names"]
    assert len(first_h8) == 5
    groups_below = sum((height["by_first_height_lower_bound"][str(h)] for h in (0, 2, 4)), [])
    low_indices = [full["ordered_columns"].index(name) for name in groups_below]
    first_indices = [full["ordered_columns"].index(name) for name in first_h8]
    result = {}
    for branch in ("plus", "minus"):
        basis = prev["branches"][branch]["remaining_source_basis"]
        assert len(basis) == 5 and rank(basis) == 5
        assert all(all(vec[i] == 0 for i in low_indices) for vec in basis)
        projection = [[vec[i] for vec in basis] for i in first_indices]
        assert rank(projection) == 5 == p["h8_first_source_coordinate_projection_rank_from_five_dimensional_h6_survivor"][branch]
        result[branch] = {"surviving_dimension": 5, "first_h8_coordinate_rank": 5,
                          "all_h0_h2_h4_coordinates_zero": True}

    report = {
        "schema": "p06-grade14-h8-boost-gap-independent-audit-v1",
        "passed": True,
        "formula": "At p(s)=sqrt(s) boost_s(z), i_p A'=B/2 and a homogeneous regular U of momentum degree m=q-1 yields a fixed-N source block with ord_s=(m+N-d/2)/2. The boost diagonalizes N, so no same-N higher s jet occurs. N+2 raises selector height N+2ord_s by four.",
        "six_h6_channel_checks": checks,
        "branches": result,
        "correction_h7": "N7+sN5+s^2N3+s^3N1",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRIMARY, FULL, HEIGHT, PREV, Q2, GEOM)},
        "scope": "Exact homogeneous strict regular-G4 boost-gap and coordinate preflight only. It proves no surviving h6 source has an h8 jet; it does not evaluate the h8 target or correction image.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
