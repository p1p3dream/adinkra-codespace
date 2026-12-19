#!/usr/bin/env python3
"""Independent exact h12 source-guided quotient/archived-row preflight."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path

from p06_grade10_h10_source_guided_independent_audit_v1 import kernel, rref

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade10-h12-source-guided-independent-audit-v1.json"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def rank(rows, width):
    return len(rref(rows, width)[1])


def combine(coeff, rows):
    return [sum(c * row[i] for c, row in zip(coeff, rows)) for i in range(38)]


def main():
    names = [
        "actual-image-curvature-fourform-grade10-h12-source-guided-preflight-v1.json",
        "actual-image-curvature-fourform-grade10-remaining-height-independent-inventory-v2.json",
        "actual-image-curvature-fourform-grade10-h8-five-row-necessary-binder-v1.json",
        "actual-image-curvature-fourform-grade10-h8-five-row-independent-binder-v1.json",
        "actual-image-curvature-fourform-grade10-h10-inherited-two-row-preflight-v1.json",
        "actual-image-curvature-fourform-grade10-full38-stream-rank.json",
        "actual-image-curvature-fourform-grade14-h10-six-source-dual-target-preflight.json",
        "actual-image-curvature-fourform-grade14-q2-theta18-00010-copies.json",
    ]
    paths = [BASE / n for n in names]
    p, heights, h8, h8ind, h10, full, archived, copies = [json.loads(path.read_text()) for path in paths]
    assert all(x["passed"] for x in (p, heights, h8, h8ind, h10, full, archived, copies))
    assert copies["geometric_equals_factor_times_copy2"] == -8
    h12 = heights["h12_candidate_blocks"]
    assert len(h12) == 21
    assert [(x["source_index"], x["radical_degree"], x["s_order"]) for x in h12] == [
        (x["index"], x["radical_degree"], x["s_order"]) for x in p["h12_candidates"]]
    groups = p["h12_source_groups"]
    A, B, C, D = (groups[k] for k in ("inherited_A", "primitive_q2_B",
                                      "primitive_q4_C", "higher_q6_q8_D"))
    assert A == [16, 17, 18, 30, 35, 37]
    assert B == [1, 2, 3] and C == list(range(10, 16)) and D == [25, 26, 27, 28, 29, 34]
    candidate = [x["source_index"] for x in h12]
    assert sorted(A + B + C + D) == candidate
    inherited = [8, 9, 24, 33, 36]
    target_h10 = [[Q(z) for z in row] for row in h10["two_by_five_inherited_raw_target_matrix"]]
    result = {}
    for sign in ("plus", "minus"):
        r17 = [[Q(z) for z in v] for v in h8["branches"][sign]["remaining_source_basis"]]
        assert len(r17) == 17 and rank(r17, 38) == 17
        h6_constraints = [[v[i] for v in r17] for i in (4, 5, 6, 7, 22, 23, 32, 0)]
        assert rank(h6_constraints, 17) == 5
        r12 = [combine(c, r17) for c in kernel(h6_constraints, 17)]
        assert len(r12) == 12 and rank(r12, 38) == 12
        h10_response = [[sum(a * v[i] for a, i in zip(row, inherited)) for v in r12]
                        for row in target_h10]
        assert rank(h10_response, 12) == 2
        r10 = [combine(c, r12) for c in kernel(h10_response, 12)]
        assert len(r10) == 10 and rank(r10, 38) == 10
        assert rank([[v[i] for i in candidate] for v in r10], 21) == 10
        nonA = B + C + D
        nonA_constraints = [[v[i] for v in r10] for i in nonA]
        assert rank(nonA_constraints, 10) == 9
        coeff = kernel(nonA_constraints, 10)
        assert len(coeff) == 1
        line = combine(coeff[0], r10)
        assert all(not line[i] for i in nonA) and any(line[i] for i in A)
        coords = [line[i] for i in A]
        assert [str(z) for z in coords] == p["branches"][sign]["A_only_source_line_coordinates"]
        image = [sum(Q(z) * line[i] for i, z in enumerate(item["row"]))
                 for item in full["branches"][sign]["image_witnesses"]]
        assert any(image)
        assert [str(z) for z in image] == p["branches"][sign]["A_only_line_nonnull_witness_values"]
        row_values = []
        for item in archived["rows"]:
            values = item["source_values"]
            mapped = [Q(values[archived["source_names"][1]]),
                      Q(values[archived["source_names"][0]]) / -8,
                      *[Q(values[name]) for name in archived["source_names"][2:]]]
            raw = sum(a * b for a, b in zip(coords, mapped))
            assert raw == 0
            row_values.append({"input": item["input"], "output": item["output"], "value": "0"})
        assert row_values == p["branches"][sign]["archived_inherited_target_rows"]
        result[sign] = {"h10_satisfying_isolated_dimension": 10,
                        "h12_candidate_coordinate_rank": 10,
                        "nonA_coordinate_rank": 9,
                        "A_only_line_dimension": 1,
                        "A_only_line_nonnull_image": [str(z) for z in image],
                        "archived_inherited_row_values": row_values}
    report = {"schema": "p06-grade10-h12-source-guided-independent-audit-v1",
              "passed": True, "branches": result,
              "h12_candidate_blocks": 21,
              "bindings": {str(path.relative_to(ROOT)): sha(path) for path in paths},
              "scope": "Independent exact 10D h10-satisfying source-side projection and A-only nonnull line. All four archived inherited h12 target rows vanish on that line after geometric copy2 factor -8, so those rows cannot by themselves eliminate the residual Fhat image. This is a source/target preflight only: actual filtered h12 jets, full target map and ambient h11 correction remain untested."}
    assert not OUT.exists()
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
