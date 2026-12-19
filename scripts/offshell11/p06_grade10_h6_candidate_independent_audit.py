#!/usr/bin/env python3
"""Independently enumerate the bounded grade-ten height-six source candidates."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade10-h6-candidate-independent-audit-v1.json"


def record(name):
    path = BASE / name
    return json.loads(path.read_text()), hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    files = {
        "producer": "actual-image-curvature-fourform-grade10-h6-candidate-inventory.json",
        "hom": "actual-image-curvature-fourform-grade10-regular-hom-inventory.json",
        "height": "actual-image-curvature-fourform-grade10-height-formula-v3.json",
        "prior14": "actual-image-curvature-fourform-grade14-q3-h4-filtered-independent-audit.json",
        "prior18": "actual-image-curvature-fourform-grade18-q3-20100-longitudinal.json",
    }
    seen = {key: record(name) for key, name in files.items()}
    d = {key: value[0] for key, value in seen.items()}
    assert seen["producer"][1] == "73b6aec686d92a7b5454c1bc8a57c587a3f20e3fe48888a968ca9fae17311511"
    all_rows = []
    for row in d["hom"]["complete_irrep_rows"]:
        q, theta, s = row["momentum_degree"], row["theta"], row["s_power"]
        formal_degree = 32 - theta
        choices = []
        for n in range(0, 17, 2):
            numerator = q - 1 + n - formal_degree // 2
            if numerator % 2:
                continue
            order = numerator // 2
            if order >= s:
                choices.append((n + 2 * order, n, order))
        assert choices
        height, n, order = min(choices)
        all_rows.append((q, theta, row["irrep"], s, row["hom_multiplicity"],
                         formal_degree, height, n, order))
    assert sum(row[4] for row in all_rows) == 38
    subset = [row for row in all_rows if row[6] == 6]
    assert sum(row[4] for row in subset) == 7
    expected = [
        (3, 16, "10010", 0, 1, 16, 6, 6, 0),
        (3, 16, "20100", 0, 3, 16, 6, 6, 0),
        (5, 20, "20100", 1, 2, 12, 6, 4, 1),
        (7, 24, "20100", 2, 1, 8, 6, 2, 2),
    ]
    assert subset == expected
    groups = d["producer"]["candidate_groups"]
    assert [(g["q"], g["theta_degree"], g["spin11_type"], g["s_power"],
             g["multiplicity"], g["formal_degree"], g["height"],
             g["first_radical_degree"], (g["height"] - g["first_radical_degree"]) // 2)
            for g in groups] == expected
    assert d["prior14"]["passed"] and [e["copy"] for e in d["prior14"]["entries"]] == [1, 3]
    assert d["prior18"]["passed"] and d["prior18"]["theta_degree"] == 24
    assert d["producer"]["N5_raw_type768_weight_columns_per_selected_row"] == 186679
    assert d["producer"]["primitive_q3_source_typing_pending"] == 4
    inputs = {str(BASE / name).replace(str(ROOT) + "/", ""): seen[key][1]
              for key, name in files.items()}
    result = {
        "schema": "p06-grade10-h6-candidate-independent-audit-v1",
        "passed": True,
        "input_sha256": inputs,
        "complete_hom_dimension": 38,
        "h6_candidate_dimension_upper_bound": 7,
        "h6_groups": [list(row) for row in subset],
        "ambient_h5_raw_types": "N5+s*N3+s^2*N1",
        "N5_weight_columns_per_row": 186679,
        "scope": "Exact corrected-valuation enumeration of seven possible first-h6 channels, with archived dressed-source provenance. Four primitive q3 theta16 actual jets and complete h6 target/correction remain open; no selector inference.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT)
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
