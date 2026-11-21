#!/usr/bin/env python3
"""Bind independently checked grade-ten height-four source and row gates."""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
OUT = P06 / "actual-image-curvature-fourform-grade10-h4-combined-independent-audit-v1.json"


def read(name):
    path = P06 / name
    return json.loads(path.read_text()), hashlib.sha256(path.read_bytes()).hexdigest()


def determinant(matrix):
    a = [list(row) for row in matrix]
    n = len(a)
    previous = 1
    sign = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            pivot = next(i for i in range(k + 1, n) if a[i][k])
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        p = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                q = a[i][j] * p - a[i][k] * a[k][j]
                assert q % previous == 0
                a[i][j] = q // previous
            a[i][k] = 0
        previous = p
    return sign * a[-1][-1]


def main():
    names = {
        "producer": "actual-image-curvature-fourform-grade10-h4-five-row-combined-binder-v2.json",
        "height": "actual-image-curvature-fourform-grade10-height-formula-v3-independent-audit.json",
        "old": "actual-image-curvature-fourform-grade10-h0-h2-exact-height-correction-independent-audit.json",
        "h2": "actual-image-curvature-fourform-grade10-h2-four-source-independent-audit.json",
        "inventory": "actual-image-curvature-fourform-grade10-h4-eleven-source-inventory.json",
        "rotor": "actual-image-curvature-fourform-grade10-h4-inventory-rotor-independent-audit.json",
        "src20010": "actual-image-curvature-fourform-grade10-q4-theta18-20010-source-independent-audit.json",
        "src30100": "actual-image-curvature-fourform-grade10-q4-theta18-30100-source-independent-audit.json",
        "rows": "actual-image-curvature-fourform-grade10-h4-five-row-independent-audit.json",
    }
    records = {key: read(name) for key, name in names.items()}
    data = {key: item[0] for key, item in records.items()}
    sha = {str(P06 / name).replace(str(ROOT) + "/", ""): records[key][1]
           for key, name in names.items()}
    producer = data["producer"]
    assert records["producer"][1] == "356c849fad8e9397dc82974590af00060c471fdb5e8c164f80df2d062d96ffb8"
    for key in ("height", "inventory", "src20010", "src30100", "rows"):
        path = str(P06 / names[key]).replace(str(ROOT) + "/", "")
        assert producer["input_sha256"][path] == records[key][1]
    assert all(record[0]["passed"] for record in records.values())
    assert data["height"]["generic_height_multiplicities"] == {
        "0": 1, "2": 4, "4": 11, "6": 7, "8": 9, "10": 6}
    assert data["old"]["actual_h0_multiplicity"] == 1
    assert data["h2"]["source_names"] == [
        "q5-theta20-30010-copy1", "q5-theta20-30010-copy2",
        "q5-theta20-40100", "q7-theta24-30010-s1"]
    assert data["h2"]["determinant"] != 0
    entries = data["inventory"]["entries"]
    names11 = [entry["name"] for entry in entries]
    assert len(names11) == len(set(names11)) == 11
    assert not (set(names11) & set(data["h2"]["source_names"]))
    assert [entry["radical_degree"] for entry in entries] == [4] * 6 + [2] * 4 + [0]
    assert [entry["explicit_s_power"] for entry in entries] == [0] * 6 + [1] * 4 + [2]
    assert [entry["split_terms"] for entry in entries[:4]] == [
        item["archive_support"] for item in data["src20010"]["entries"]]
    assert [item["copy"] for item in data["src30100"]["entries"]] == [1, 2]
    assert all(item["cyclic_all_masks_equal"] for item in data["src20010"]["entries"])
    assert all(item["all_masks_equal"] for item in data["src30100"]["entries"])
    assert data["src20010"]["four_copy_minor"] != 0
    assert data["src30100"]["two_copy_minor"] != 0
    assert data["rotor"]["passed"]
    rows = data["rows"]["selected_rows"]
    assert len(rows) == 5
    assert all(len(row["values"]) == 11 for row in rows)
    det = determinant([row["values"][:5] for row in rows])
    assert det == data["rows"]["first_five_minor"] == producer["five_row_minor"]
    assert data["rows"]["N3_complete_raw_columns_per_row"] == 24484
    assert data["rows"]["N1_complete_raw_columns_per_row"] == 636
    assert producer["complete_abstract_source_dimension"] == 38
    assert producer["prior_h0_h2_excluded_coordinates"] == 5
    assert producer["actual_h4_first_height_coordinates"] == 11
    assert producer["independent_h4_linear_relations"] == 5
    result = {
        "schema": "p06-grade10-h4-combined-independent-audit-v1",
        "passed": True,
        "producer_sha256": records["producer"][1],
        "input_sha256": sha,
        "source_dimension": 38,
        "prior_h0_h2_excluded_coordinates": 5,
        "h4_complete_source_coordinates": 11,
        "h4_rows": [[row["input"], row["output"]] for row in rows],
        "h4_first_five_exact_minor": det,
        "h4_rank_lower_bound": 5,
        "ambient_correction_raw_columns_zero_per_row": {"N3": 24484, "N1": 636},
        "scope": "Five independent necessary h4 relations on all eleven actual first-h4 source channels after h0/h2 exclusions. Selected target rows and complete same-row ambient N3+sN1 zeros are bound. No full C_sigma kernel, later-height selector, or mixed-grade claim.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT)
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
