#!/usr/bin/env python3
"""Independent exact h12 single-row necessary-gate and correction binding."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRODUCER = BASE / "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-binder-v1.json"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-row0-2-necessary-independent-audit-v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rank(rows):
    pivots = {}
    for row in rows:
        row = [Q(x) for x in row]
        for p, old in sorted(pivots.items()):
            if row[p]:
                a = row[p]
                row = [x - a * y for x, y in zip(row, old)]
        p = next((i for i, x in enumerate(row) if x), None)
        if p is not None:
            a = row[p]
            pivots[p] = [x / a for x in row]
    return len(pivots)


def dot(a, b):
    return sum(Q(x) * Q(y) for x, y in zip(a, b))


def main():
    assert not OUT.exists()
    p = json.loads(PRODUCER.read_text())
    assert p["passed"]
    inputs = {}
    for rel, digest in p["input_sha256"].items():
        path = ROOT / rel
        assert sha(path) == digest, rel
        inputs[path.name] = json.loads(path.read_text())
    full = inputs["actual-image-curvature-fourform-grade10-h12-full21-row0-2-dual-independent-v1.json"]
    h10 = inputs["actual-image-curvature-fourform-grade10-h10-full-active-two-row-binder-v1.json"]
    h10audit = inputs["actual-image-curvature-fourform-grade10-h10-full-active-two-row-independent-audit-v1.json"]
    image = inputs["actual-image-curvature-fourform-grade10-full38-stream-rank.json"]
    assert full["passed"] and h10audit["passed"]
    raw = [0] * 38
    for cell in full["source_rows"]:
        assert raw[cell["index"]] == 0
        raw[cell["index"]] = cell["raw_row_value"]
    assert raw == p["full38_raw_target_row"]
    counts = {1: 636, 3: 24484, 5: 186679, 7: 477743, 9: 477743, 11: 186679}
    sector_hashes = {}
    for degree, count in counts.items():
        name = f"actual-image-curvature-fourform-grade10-h12-h11-n{degree}-row0-2-independent-audit-v1.json"
        obj = inputs[name]
        assert obj["passed"]
        if degree == 1:
            assert obj["total_raw_target_weight_columns_per_row"] == count
            assert len(obj["rows"]) == 1 and obj["rows"][0]["input"] == 0 and obj["rows"][0]["output"] == 2
        else:
            assert sum(x["raw_target_weight_columns"] for x in obj["entries"]) == count
            assert all(x["all_rows_zero"] and x["unit_input_output"] == [0, 2] for x in obj["entries"])
        sector_hashes[str(degree)] = p["input_sha256"][str((BASE / name).relative_to(ROOT))]
    assert inputs["actual-image-curvature-fourform-grade10-h12-h11-n7-control-independent-v1.json"]["passed"]
    assert inputs["actual-image-curvature-fourform-grade10-h12-h11-n9-n11-controls-independent-v1.json"]["passed"]
    assert inputs["actual-image-curvature-fourform-grade10-h12-h11-lower-controls-independent-v1.json"]["passed"]
    result = {}
    for branch in ("plus", "minus"):
        basis15 = h10["branches"][branch]["remaining_source_basis"]
        assert len(basis15) == 15 and rank(basis15) == 15
        response = [dot(raw, vector) for vector in basis15]
        assert any(response) and rank([response]) == 1
        basis14 = p["branches"][branch]["remaining_source_basis"]
        assert len(basis14) == 14 and rank(basis14) == 14
        assert all(dot(raw, vector) == 0 for vector in basis14)
        assert rank(basis15 + basis14) == 15
        witnesses = image["branches"][branch]["image_witnesses"]
        mat = [[dot(w["row"], vector) for vector in basis14] for w in witnesses]
        assert rank(mat) == 3
        result[branch] = {"h10_source_dimension": 15, "literal_h12_rank": 1,
                          "necessary_survivor_dimension": 14, "nonnull_image_witness_rank": 3,
                          "response_first_six": [str(x) for x in response[:6]]}
    report = {"schema": "p06-grade10-h12-row0-2-necessary-independent-audit-v1",
              "passed": True, "branches": result, "all_six_ambient_corrections": sector_hashes,
              "bindings": {str(PRODUCER.relative_to(ROOT)): sha(PRODUCER), **p["input_sha256"]},
              "scope": "Exact selected h12 row0-to2 necessary 15-to14 reduction in both branches, with all 21 source coefficients, all six h11 ambient raw-weight correction screens, unrestricted controls, and rank-three normalized nonnull image witnesses. No full h12 output or grade-ten selector theorem."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
